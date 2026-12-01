"""Assemble a local GT-only whole panel from the exact common site rows."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import fcntl
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from check_panel import FORMAT, QUERY_TIMEOUT, panel_sources, stamp, write_json


def file_hash(path):
    result=sha256()
    with path.open('rb') as file:
        for block in iter(lambda: file.read(2**20),b''):
            result.update(block)
    return result.hexdigest()


def query_lines(tool,path,fmt):
    command=[tool,'query','-f',fmt,str(path)]
    with subprocess.Popen(command,stdout=subprocess.PIPE) as process:
        try:
            yield from process.stdout
        except BaseException:
            process.kill()
            raise
        if process.wait()!=0:
            raise RuntimeError(f'bcftools query failed: {path.name}')


def read_data(path):
    with path.open(encoding='utf-8-sig',newline='') as document:
        return list(csv.DictReader(document,delimiter='\t'))


def main(args):
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/'assemble.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assemble(args)


def assemble(args):
    joint=args.joint
    b=args.bcftools
    source_count,sources=panel_sources(args.metadata,joint,b)
    checkpoint=args.preflight/'panel_check.json'
    site_rows=args.preflight/'strict_common_site_rows.txt'
    audit=json.loads(checkpoint.read_text())
    if audit['status'] not in ('PASS','PASS_STRICT_INTERSECTION') or audit['retained_registry']!=source_count:
        raise ValueError('Run a successful full-panel preflight before assembly.')
    keep={int(x) for x in site_rows.read_text().splitlines()}
    total=audit['joint_panel']['records']
    if not keep or len(keep)!=audit['common_exact_site_rows'] or min(keep)<1 or max(keep)>total:
        raise ValueError('Bad exact-common-site receipt.')
    withheld={d['row'] for v in audit['supplementary_panels'].values() for d in v['discordance']}
    if keep != set(range(1,total+1))-withheld:
        raise ValueError('Common rows disagree with the mutually checked records.')

    key_rows=read_data(args.key)
    keyed={r['sample']:r for r in key_rows}
    if len(keyed)!=len(key_rows):
        raise ValueError('Duplicate alias in the curated ID key.')
    samples=read_data(args.samples)
    alias=[r['sample'] for r in samples]
    eligible={a for a,r in keyed.items() if r['pilot_status']=='pilot_included'}
    if (len(set(alias))!=len(alias) or set(alias)!=eligible
            or any(keyed[r['sample']]['group']!=r['group'] for r in samples)):
        raise ValueError('Sample-group table and curated pilot dispositions disagree.')
    groups=read_data(args.groups)
    if len({g['group'] for g in groups})!=len(groups) or {g['group'] for g in groups}!={r['group'] for r in samples}:
        raise ValueError('Climate groups differ from the frozen sample table.')
    genotyped=[keyed[a]['vcf_sample_id'] for a in alias]
    if len(set(genotyped))!=len(genotyped):
        raise ValueError('The frozen cohort assigns multiple aliases to a genotype.')

    joint_header=sources[0][2]
    joint_positions={name:i for i,name in enumerate(joint_header)}
    supplementary={name:(label,path) for label,path,[name] in sources[1:]}
    if not set(genotyped)<=set(joint_positions)|set(supplementary):
        raise ValueError('A frozen sample is absent from the audited genotype files.')
    inputs={'preflight_sha256':file_hash(checkpoint),'site_rows_sha256':file_hash(site_rows),
            'samples_sha256':file_hash(args.samples),'groups_sha256':file_hash(args.groups),
            'key_sha256':file_hash(args.key),'config_template_sha256':file_hash(args.config_template),
            'assembly_script_sha256':file_hash(Path(__file__))}

    def verify_sources():
        for label,path,_ in sources:
            info=json.loads((args.preflight/'state'/f'{label}.json').read_text())['identity']
            current=path.stat()
            if info['bytes']!=current.st_size or info['mtime_ns']!=current.st_mtime_ns:
                raise ValueError(f'Source updated after preflight: {label}. Recheck the panel.')

    verify_sources()
    report=args.out/'assembly_report.json'
    if report.is_file():
        value=json.loads(report.read_text())
        if value['inputs']==inputs and all(file_hash(args.out/p)==h for p,h in value['outputs'].items()):
            print(f'[{stamp()}] REUSE verified assembly.',flush=True)
            return
        raise ValueError('Assembly inputs changed. Use a new output directory.')

    fmt=FORMAT[:-2]+r'[\t%GT]\n'
    needed=[n for n in genotyped if n in supplementary]
    progress=args.out/'progress.json'
    write_json(progress,{'status':'reading supplementary calls','finished':0,'total':len(needed),'unit':'calls'})

    def collect(name):
        label,path=supplementary[name]
        calls=[]
        variants=sha256()
        for line in query_lines(b,path,fmt):
            key,gt=line.rstrip(b'\n').rsplit(b'\t',1)
            variants.update(key+b'\n')
            calls.append(gt)
        expected=audit['supplementary_panels'][label]['ordered_site_key_sha256']
        if len(calls)!=total or variants.hexdigest()!=expected:
            raise ValueError(f'Supplementary key stream changed: {label}')
        return name,calls

    extra={}
    with ThreadPoolExecutor(max_workers=4) as workers:
        for i,(name,calls) in enumerate(workers.map(collect,needed),1):
            extra[name]=calls
            write_json(progress,{'status':'reading supplementary calls','finished':i,'total':len(needed),'unit':'calls'})
    header=subprocess.check_output([b,'view','-h',str(joint)],timeout=QUERY_TIMEOUT)
    contigs=b''.join(line+b'\n' for line in header.splitlines() if line.startswith(b'##contig='))
    columns=[joint_positions.get(name) for name in genotyped]
    source_hash=sha256()
    projected_hash=sha256()
    with TemporaryDirectory(prefix='.panel-',dir=args.out) as tmp:
        stage=Path(tmp)
        bundle=stage/'strict_common.gt.bcf'
        writer=[b,'view','--no-version','-Ob','-o',str(bundle),'-']
        with subprocess.Popen(writer,stdin=subprocess.PIPE) as writer_proc:
            sink=writer_proc.stdin
            sink.write(b'##fileformat=VCFv4.2\n'+contigs)
            sink.write(b'##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n')
            sink.write(b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Observed genotype">\n')
            sink.write(b'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+ '\t'.join(alias).encode()+b'\n')
            for i,line in enumerate(query_lines(b,joint,fmt),1):
                chrom,pos,end,record,ref,alt,gt=line.rstrip(b'\n').split(b'\t',6)
                key=b'\t'.join((chrom,pos,end,record,ref,alt))
                source_hash.update(key+b'\n')
                if i in keep:
                    calls=gt.split(b'\t')
                    mapped=[calls[position] if position is not None else extra[name][i-1]
                            for name,position in zip(genotyped,columns)]
                    gt_output=b'\t'.join(mapped)+b'\n'
                    sink.write(b'\t'.join((chrom,pos,record,ref,alt,b'.',b'.',b'END='+end,b'GT'))+b'\t'+gt_output)
                    projected_hash.update(key+b'\t'+gt_output)
                if i%2000==0:
                    write_json(progress,{'status':'assembling panel','finished':i,'total':total,'unit':'records'})
            sink.close()
            if writer_proc.wait()!=0:
                raise RuntimeError('Final BCF writer failed.')
        if source_hash.hexdigest()!=audit['joint_panel']['ordered_site_key_sha256']:
            raise ValueError('Joint key stream changed after preflight.')
        subprocess.run([b,'index',str(bundle)],check=True,timeout=QUERY_TIMEOUT)
        actual=subprocess.check_output([b,'query','-l',str(bundle)],text=True,timeout=QUERY_TIMEOUT).splitlines()
        if actual!=alias:
            raise ValueError('Output genotype header order changed.')
        written=sha256()
        write_json(progress,{'status':'verifying phase and GT fields','finished':0,'total':len(keep),'unit':'records'})
        for n,line in enumerate(query_lines(b,bundle,fmt),1):
            written.update(line)
            if n%4000==0:
                write_json(progress,{'status':'verifying phase and GT fields','finished':n,'total':len(keep),'unit':'records'})
        if n!=len(keep) or written.digest()!=projected_hash.digest():
            raise ValueError('Written genotype matrix disagrees with the streamed expected calls.')
        verify_sources()
        shutil.copyfile(args.samples,stage/'samples.tsv')
        shutil.copyfile(args.groups,stage/'groups.tsv')
        cfg=json.loads(args.config_template.read_text())
        cfg.update(genotype_format='vcf_bcf',genotype=bundle.name,kind='observed',
                   samples='samples.tsv',groups='groups.tsv',rda_blocked=True)
        write_json(stage/'run.json',cfg)
        artifacts={p.name:file_hash(p) for p in stage.iterdir()}
        for p in stage.iterdir():
            p.replace(args.out/p.name)
        value={'status':'PASS','records':len(keep),'excluded_discordant_rows':len(withheld),
               'samples':len(alias),'groups':len(groups),'joint_samples_included':len(alias)-len(needed),
               'supplementary_samples_included':len(needed),'verified_gt_fields':len(keep)*len(alias),
               'ordered_genotype_sha256':written.hexdigest(),'inputs':inputs,'outputs':artifacts}
        write_json(report,value)
    write_json(progress,{'status':'complete','finished':len(keep),'total':len(keep),'unit':'records'})
    print(f'[{stamp()}] PASS: {len(keep)} records, {len(alias)} samples, {len(keep)*len(alias)} verified GT fields.',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('metadata','joint','preflight','out','key','samples','groups','config-template'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--bcftools',default='bcftools')
    main(p.parse_args())
