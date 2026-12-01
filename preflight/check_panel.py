"""Check the complete joint VCF and supplementary single-sample panel keys."""
import argparse
from collections import Counter
import csv
from datetime import datetime
import fcntl
import gzip
from hashlib import sha256
import json
from pathlib import Path
from queue import Queue
import subprocess
import sys
from threading import Thread

FORMAT = r'%CHROM\t%POS\t%END\t%ID\t%REF\t%ALT\n'
QUERY_TIMEOUT = 21600


def write_json(path, value):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(value, indent=2)+'\n')
    temp.replace(path)


def stamp():
    return datetime.now().astimezone().isoformat(timespec='seconds')


def input_identity(path):
    stat = path.stat()
    return {'bytes':stat.st_size,'mtime_ns':stat.st_mtime_ns}


def panel_sources(metadata, joint, tool):
    with metadata.open(encoding='utf-8-sig', newline='') as stream:
        rows = sorted(csv.DictReader(stream, delimiter='\t'),key=lambda r:r['id'])
    ids = [r['id'] for r in rows]
    samples = [r['vcf_sample_id'] for r in rows]
    if not rows or not all(ids) or not all(samples) or len(set(ids))!=len(rows) or len(set(samples))!=len(rows):
        raise ValueError('Curated IDs must be nonempty and unique.')
    declared = {row['vcf_sample_id']:int(row['joint_vcf_column']) for row in rows if row['joint_vcf_column']}
    actual = subprocess.check_output([tool,'query','-l',str(joint)],text=True,timeout=QUERY_TIMEOUT).splitlines()
    if declared != {sample:i+10 for i,sample in enumerate(actual)} or len(actual)!=len(declared):
        raise ValueError('The current joint VCF header differs from curated column declarations.')
    sources = [('joint',joint,actual)]
    for i,row in enumerate(rows,1):
        if not row['joint_vcf_column']:
            path = Path(row['vcf'])
            path = path if path.is_absolute() else metadata.parent/path
            sources.append((f'P{i:04d}',path,[row['vcf_sample_id']]))
    return len(rows), sources


def panel_key(tool, path, reference=None, save_keys=None):
    digest = sha256()
    contigs = Counter()
    keys = [] if save_keys else None
    duplicated = set()
    discordance = []
    seen = set()
    command=[tool,'query','-f',FORMAT,str(path)]
    with subprocess.Popen(command,stdout=subprocess.PIPE) as process:
        try:
            for i,line in enumerate(process.stdout):
                fields = line.rstrip(b'\n').split(b'\t')
                if len(fields)!=6:
                    raise ValueError('Malformed VCF key stream.')
                digest.update(line)
                contigs[fields[0].decode('ascii')]+=1
                site=tuple(fields[j] for j in (0,1,3))
                if site in seen:
                    duplicated.add(site)
                seen.add(site)
                if keys is not None:
                    keys.append(line)
                if reference is not None and (i>=len(reference) or line!=reference[i]):
                    if i>=len(reference):
                        differences=['extra_record']
                        reason='extra_record'
                    else:
                        expected=reference[i].rstrip(b'\n').split(b'\t')
                        differences=[name for name,a,b in zip(('CHROM','POS','END','ID','REF','ALT'),expected,fields) if a!=b]
                        reason='site_order_or_identity' if any(x in differences for x in ('CHROM','POS','ID')) else 'fixed_representation'
                        if differences==['ALT']:
                            aa,bb=(x.split(b',') for x in (expected[5],fields[5]))
                            reason=('alt_order_only' if len(aa)==len(set(aa))==len(bb)==len(set(bb)) and set(aa)==set(bb)
                                    else 'alt_sequence_or_set_differs')
                    discordance.append({'row':i+1,'fields':differences,'reason':reason})
        except BaseException:
            process.kill()
            raise
        if process.wait() != 0:
            raise RuntimeError(f'bcftools key query failed: {path.name}')
    if not contigs:
        raise ValueError('No variant records found.')
    if save_keys:
        partial=save_keys.with_suffix('.tmp')
        with gzip.open(partial,'wb') as stream:
            stream.writelines(keys)
        partial.replace(save_keys)
    return {'records':sum(contigs.values()), 'ordered_site_key_sha256':digest.hexdigest(),
            'contig_records':dict(contigs), 'duplicate_site_ids':len(duplicated),
            'discordance':discordance}


def check_file(item, tool, state, software, reference=None, save_keys=None):
    label, path, expected = item
    # The local checkpoint records the source location and headers. The public receipt omits them.
    identity={'path':str(path.resolve()),**input_identity(path),'expected_header':expected,'software':software}
    checkpoint=state/f'{label}.json'
    if checkpoint.is_file() and (not save_keys or save_keys.exists()):
        try:
            saved=json.loads(checkpoint.read_text())
        except (ValueError,OSError):
            saved={}
        if saved.get('identity') == identity and 'panel' in saved:
            return saved['panel'],True
    actual = subprocess.check_output([tool,'query','-l',str(path)],text=True,timeout=QUERY_TIMEOUT).splitlines()
    if actual != expected:
        raise ValueError(f'Unexpected sample header: {label}')
    counts=panel_key(tool,path,reference,save_keys)
    if any(input_identity(path)[k]!=identity[k] for k in ('bytes','mtime_ns')):
        raise ValueError(f'Input changed during scan: {label}')
    write_json(checkpoint,{'identity':identity,'panel':counts})
    return counts,False


def run(args):
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/'check.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        state=args.out/'state'
        state.mkdir(exist_ok=True)
        software=subprocess.check_output([args.bcftools,'--version'],text=True,timeout=120).splitlines()[0]
        software += ' | '+sha256(Path(__file__).read_bytes()).hexdigest()
        retained,sources=panel_sources(args.metadata,args.joint,args.bcftools)
        progress=args.out/'progress.json'
        write_json(progress,{'status':'running','finished':0,'total':len(sources)})
        keys=state/'joint_keys.tsv.gz'
        base,reused=check_file(sources[0],args.bcftools,state,software,save_keys=keys)
        with gzip.open(keys,'rb') as stream:
            reference=stream.readlines()
        if len(reference)!=base['records'] or sha256(b''.join(reference)).hexdigest()!=base['ordered_site_key_sha256']:
            raise ValueError('Joint reference checkpoint checksum differs. Use a fresh output directory.')
        software += ' | '+base['ordered_site_key_sha256']
        counts={'joint':base}
        print(f'[{stamp()}] 1/{len(sources)} joint '+('REUSE' if reused else 'checked'),flush=True)
        tasks=Queue()
        results=Queue()
        for item in sources[1:]:
            tasks.put(item)
        for _ in range(min(args.workers,len(sources))):
            tasks.put(None)

        def work():
            while (item:=tasks.get()) is not None:
                label=item[0]
                try:
                    result,reused=check_file(item,args.bcftools,state,software,reference)
                    results.put((label,result,reused,None))
                except Exception as error:
                    results.put((label,None,False,str(error)))

        errors={}
        write_json(progress,{'status':'running','finished':1,'total':len(sources)})
        for _ in range(min(args.workers,len(sources))):
            Thread(target=work,daemon=True).start()
        for i in range(2,len(sources)+1):
            label,result,reused,error=results.get()
            if error:
                errors[label]=error
            else:
                counts[label]=result
            print(f'[{stamp()}] {i}/{len(sources)} {label} '+(error or ('REUSE' if reused else 'checked')),flush=True)
            write_json(args.out/'progress.json',{'status':'running','finished':i,'total':len(sources),
                                               'last':label,'errors':len(errors)})
        separate={k:v for k,v in sorted(counts.items()) if k!='joint'}
        good={k:v for k,v in separate.items() if v['ordered_site_key_sha256']==base['ordered_site_key_sha256']}
        hard_failures={k for k,v in separate.items() if v['records']!=base['records'] or v['duplicate_site_ids']
                       or any(d['reason'] in ('site_order_or_identity','extra_record') for d in v['discordance'])}
        union=sorted({d['row'] for v in separate.values() for d in v['discordance']})
        reasons=Counter(d['reason'] for v in separate.values() for d in v['discordance'])
        comparable=not errors and not hard_failures and not base['duplicate_site_ids']
        if comparable:
            outcome='PASS' if not union else 'PASS_STRICT_INTERSECTION'
            keep_mask=set(union)
            keep=args.out/'strict_common_site_rows.txt'
            keep.write_text(''.join(f'{i}\n' for i in range(1,base['records']+1) if i not in keep_mask))
            site_diff=args.out/'discordant_site_keys.tsv'
            with site_diff.open('w') as f:
                f.write('row\tchrom\tposition\tend\tgraph_id\n')
                for row in union:
                    chrom,pos,end,variant,*_=reference[row-1].decode().rstrip('\n').split('\t')
                    f.write(f'{row}\t{chrom}\t{pos}\t{end}\t{variant}\n')
        else:
            outcome='FAIL'
        receipt={'status':outcome,'retained_registry':retained,
                 'joint_samples':len(sources[0][2]),'supplementary_files':len(sources)-1,
                 'supplementary_exact_full_panel_matches':len(good),
                 'supplementary_key_mismatches':sorted(set(separate)-set(good)),
                 'failed_file_aliases':sorted(errors),'unsafe_identity_or_record_count':sorted(hard_failures),
                 'site_key':['CHROM','POS','END','ID','REF','ALT'],
                 'common_exact_site_rows':base['records']-len(union) if comparable else None,
                 'excluded_discordant_rows':len(union) if comparable else None,
                 'discordance_file_record_counts':dict(sorted(reasons.items())),
                 'joint_panel':base,'supplementary_panels':separate,
                 'scope':'Sample headers and ordered site keys. No joint genotypes were written.'}
        write_json(args.out/'panel_check.json',receipt)
        write_json(progress,{'status':'complete' if comparable else 'failed',
                             'finished':len(sources),'total':len(sources),'errors':len(errors)})
        print(f'[{stamp()}] {outcome}: {len(good)}/{len(sources)-1} exact full-file matches, {len(union)} discordant rows.',flush=True)
        return comparable


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--metadata',type=Path,required=True)
    p.add_argument('--joint',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--bcftools',default='bcftools')
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    if args.workers<1:
        p.error('--workers must be positive')
    sys.exit(not run(args))
