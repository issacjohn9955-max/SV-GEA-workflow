"""Render project figures from native statistical outputs and optional annotated inputs."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
import scipy

from shared.core import CORE, PCS, Run, table
from shared.extended import EXTENDED

HERE = Path(__file__).resolve().parent
SHARED = HERE / 'shared'


def checksum(path):
    digest = sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(2**20), b''):
            digest.update(block)
    return digest.hexdigest()


def source_files(args):
    keys = {f'code/{p.name}': p for p in (Path(__file__), SHARED/'core.py', SHARED/'extended.py')}
    keys['style']=SHARED/'sv_gea.mplstyle'
    keys['basemap']=SHARED/'assets/world_countries_110m.geojson'
    if args.run:
        keys.update({f'run/{name}':args.run/name for name in ['progress.json','prepared/settings.json']})
        stages = ['prepared','summary','ml',*[f'{m}_pc{pc}' for m in ('lfmm','rda','partial') for pc in PCS]]
        for stage in stages:
            keys.update({f'run/{stage}/{p.name}':p for p in (args.run/stage).glob('*.tsv*')})
    if args.audit:
        keys.update({f'audit/{p.name}':p for p in args.audit.iterdir()
                     if p.name in ('cohort_summary.json','retained_sample_alignment.tsv')})
    if args.extensions:
        keys['extension/dataset.json']=args.extensions/'dataset.json'
        for name in {name for _,files in EXTENDED.values() for name in files}:
            source=args.extensions/name
            if source.is_file():
                keys[f'extension/{name}']=source
    return {name:checksum(path) for name,path in sorted(keys.items())}


def render(args):
    if args.audit and not args.audit.is_dir():
        raise ValueError('Audit directory does not exist.')
    provenance = {'inputs':source_files(args),'pc':args.pc,'environment':args.environment,
                  'locus':args.locus,'label':args.label,
                  'software':{'matplotlib':matplotlib.__version__,'numpy':np.__version__,
                              'pandas':pd.__version__,'scipy':scipy.__version__}}
    if args.out.exists():
        proof = args.out/'provenance.json'
        checksums = args.out/'SHA256SUMS'
        if proof.is_file() and checksums.is_file() and json.loads(proof.read_text())==provenance:
            if all(checksum(args.out/name)==digest for digest,name in
                   (line.split('  ',1) for line in checksums.read_text().splitlines())):
                print(f'Reused verified figures: {args.out}',flush=True)
                return
        raise ValueError('Choose a fresh figure output directory for changed or incomplete inputs.')
    run = Run(args.run,args.audit,args.pc,args.environment,args.locus) if args.run else None
    if run and args.audit:
        audit_file = args.audit/'retained_sample_alignment.tsv'
        if audit_file.is_file():
            data=table(audit_file)
            mask=data.pilot_status.eq('pilot_included') if 'pilot_status' in data else np.ones(len(data),bool)
            if set(data.loc[mask,'sample'])!=set(run.person.id):
                raise ValueError('Audit sample IDs differ from the workflow cohort.')
    plan=[]
    if run:
        kind=run.settings['kind']
        label=args.label or ('Observed SV workflow' if kind=='observed' else 'Synthetic SV workflow demo')
        plan.extend((name,func,run,kind,label,'Completed statistical run') for name,func in CORE.items())
    if args.extensions:
        meta=json.loads((args.extensions/'dataset.json').read_text())
        kind,label=meta['kind'],meta['label']
        if kind not in ('observed','synthetic') or not label:
            raise ValueError('Extension dataset.json requires kind observed/synthetic and a nonempty label.')
        for name,(func,files) in EXTENDED.items():
            source=args.extensions if all((args.extensions/f).is_file() for f in files) else None
            plan.append((name,func,source,kind,label,', '.join(files)))
    plt.style.use(str(SHARED/'sv_gea.mplstyle'))
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(prefix='.figures-',dir=args.out.parent) as tmp:
        output=Path(tmp)/'artifacts'
        output.mkdir()
        records = []
        with PdfPages(output/'gallery.pdf',metadata={'Title':'SV genotype–environment figures'}) as gallery:
            for name,func,source,kind,label,required in plan:
                if source is None:
                    records.append((name,'missing_inputs',kind,'','',required))
                    continue
                stamp = datetime.now(timezone.utc).isoformat(timespec='seconds')
                print(f'[{stamp}] Render {name}',flush=True)
                fig=func(source)
                try:
                    fig.text(.99,-.036,f'{kind.upper()}  |  {label}',ha='right',va='bottom',fontsize=7,color='#536b7d')
                    fig.savefig(output/f'{name}.png',bbox_inches='tight',pad_inches=.12)
                    fig.savefig(output/f'{name}.pdf',bbox_inches='tight',pad_inches=.12)
                    gallery.savefig(fig,bbox_inches='tight',pad_inches=.12)
                finally:
                    plt.close(fig)
                records.append((name,'rendered',kind,f'{name}.png',f'{name}.pdf',required))
        if not any(row[1]=='rendered' for row in records):
            raise ValueError('No figures can be rendered from the supplied inputs.')
        pd.DataFrame(records,columns=['figure','status','kind','png','pdf','required_inputs']).to_csv(
            output/'manifest.tsv',sep='\t',index=False)
        (output/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
        (output/'SHA256SUMS').write_text(''.join(f'{checksum(p)}  {p.name}\n' for p in sorted(output.iterdir())))
        output.rename(args.out)
    count=sum(x[1]=='rendered' for x in records)
    print(f'Created {count} figures: {args.out}',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path)
    parser.add_argument('--audit',type=Path)
    parser.add_argument('--extensions',type=Path)
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--pc',type=int,choices=PCS,default=3)
    parser.add_argument('--environment')
    parser.add_argument('--locus')
    parser.add_argument('--label')
    args=parser.parse_args()
    if not (args.run or args.extensions) or (args.audit and not args.run):
        parser.error('provide --run, --extensions, or both; --audit requires --run')
    render(args)
