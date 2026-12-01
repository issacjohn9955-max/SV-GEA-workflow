"""Create minimal synthetic input examples for every extension recipe."""
import argparse
from itertools import product
import json
from pathlib import Path
import numpy as np
import pandas as pd


def build(folder):
    rng=np.random.default_rng(411)
    folder.mkdir(parents=True,exist_ok=True)
    def emit(name,columns,rows):
        pd.DataFrame(rows,columns=columns.split()).to_csv(folder/f'{name}.tsv',index=False,sep='\t',float_format='%.8g')

    (folder/'dataset.json').write_text(json.dumps({'kind':'synthetic','label':'Extension input schema demo'},indent=2)+'\n')
    zones=['Dry','Temperate','Humid']
    emit('sampling_sites','lon lat region n',((90+4*i+rng.normal(),23+i+rng.normal(),z,7+3*i+j)
         for i,z in enumerate(zones) for j in range(4)))
    emit('matched_pca','sample zone sv_pc1 sv_pc2 snp_pc1 snp_pc2',(
        (f'S{i:02d}',zones[i%3],i%3+rng.normal(0,.4),rng.normal(0,.5),i%3+rng.normal(0,.5),rng.normal(0,.6))
        for i in range(24)))
    emit('ancestry','sample order K1 K2 K3',((f'T{i:02d}',i,*rng.dirichlet([2+(i%3),2,3])) for i in range(1,17)))
    emit('tree_edges','x0 y0 x1 y1',[(0,1,0,16)]+[(0,i,1-.04*(i%6),i) for i in range(1,17)])
    markers=[f'V{i}' for i in range(1,13)]
    emit('regional_association','locus position model p estimate',((m,1_100_000+i*14000,
          comparison,10**(-abs(rng.normal(2.5,1))),rng.normal()) for comparison in ['Joint','Conditional'] for i,m in enumerate(markers)))
    emit('regional_features','start end strand label',[(1080000,1170000,'+','Gene A'),(1140000,1220000,'-','Gene B'),
                                                         (1227000,1280000,'+','Gene C')])
    emit('regional_ld','left right r2',((a,b,np.exp(-abs(i-j)/3)) for i,a in enumerate(markers)
                                      for j,b in enumerate(markers) if j>=i))
    env=['BIO3','BIO15','BIO18','Wind','Solar radiation']
    emit('fit_comparison','model environment estimate se discoveries tested',
          ((m,e,rng.normal(0,.7),rng.uniform(.13,.32),rng.integers(2,24),180)
           for m,e in product(['Single environment','Joint K5','Joint K10'],env)))
    emit('external_validation','cohort estimate low high n',[(f'Region {i}',.25-.09*i,.02-.09*i,.48-.09*i,30+i*14)
                                                               for i in range(1,6)])
    emit('scenario_evidence','scenario locus environment q',((name,m,e,rng.uniform(0,.11))
          for name,m,e in product(['Strict','Expanded','Region holdout'],markers,env[:3])))
    emit('te_enrichment','family n_candidate n_eligible odds_ratio q',
          [('LINE',27,135,1.4,.03),('LTR',11,100,.8,.5),('SINE',12,85,1.2,.25),('DNA',5,57,.6,.31)])
    emit('genome_tracks','chrom start end track value',
          ((f'{i}',j*100000,(j+1)*100000,name,rng.uniform(.03,.9)) for i in range(1,7)
           for j in range(12-i) for name in ['SV density','LINE coverage','LTR coverage']))
    emit('niche_points','cohort axis1 axis2',((name,rng.normal(i*.7,.8),rng.normal(0,.7))
          for i,name in enumerate(['Observed range','Comparison range']) for j in range(70)))
    emit('niche_null','kind statistic',[('observed',.55)]+[('null',x) for x in rng.beta(7,6,200)])
    emit('isolation','marker_set geo_km environment_distance genetic_distance',
          ((name,g,e,.2+.0001*g+.08*e+rng.uniform(0,.12)) for name in ['All variants','Candidate subset']
          for g,e in zip(rng.uniform(3,4000,110),rng.uniform(.04,6,110))))
    emit('variable_importance','model environment importance',
          ((m,e,rng.uniform(.03,.35)) for m,e in product(['RDA contribution','Prediction gain'],env)))
    emit('architecture','track start end label',[(name,left,right,label) for name,parts in {
          'LINE / CR1':[(0,90,'5′'),(110,730,'ORF'),(745,900,'3′')],
          'LTR / ERV':[(0,100,'LTR'),(125,770,'Internal'),(795,895,'LTR')],
          'SINE':[(30,330,'Core'),(330,435,'Tail')],
          'DNA / TIR':[(20,100,'TIR'),(125,595,'Internal'),(620,700,'TIR')],
          'Alternate SV':[(35,145,'Flank'),(175,660,'Inserted segment'),(685,870,'Flank')],
          }.items() for left,right,label in parts])
    emit('pangenome','variant_class frequency',((name,rate) for i,name in enumerate(['Insertion','Deletion','Other'])
                                                for rate in rng.beta(1+i*.45,3,110)))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    build(parser.parse_args().output)
