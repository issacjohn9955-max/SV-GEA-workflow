"""Scientific figures from a completed native SV-GEA output tree."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import numpy as np
import pandas as pd
from scipy.stats import rankdata

BLUE, TEAL, RED, GOLD, GREY = '#276493', '#0f877c', '#ae503f', '#b38528', '#748393'
PCS = (3, 5, 10)
MODELS = ('mean', 'geography', 'sv', 'geography_sv')
MODEL_NAMES = ('Training mean', 'Geography', 'SV', 'Geography + SV')
MODEL_COLORS = (GREY, BLUE, GOLD, TEAL)


def table(path, **kwargs):
    kwargs.setdefault('dtype', {'id':str,'group':str,'sample':str,'locus':str})
    return pd.read_csv(path, sep='\t', **kwargs)


def figure(title, cols=1, rows=1, width=None, height=None):
    fig, ax = plt.subplots(rows, cols, squeeze=False, figsize=(width or 4.2*cols, height or 3.25*rows+.45))
    fig.suptitle(title, fontsize=14, weight='bold')
    return fig, ax.ravel()


def plog(p):
    return -np.log10(np.clip(np.asarray(p,float), np.finfo(float).tiny, 1))


def panels(axes, titles):
    for ax, title in zip(axes,titles):
        ax.set_title(title,loc='left')


def chrom_key(value):
    value = str(value)
    cleaned = value.removeprefix('chr')
    return (not cleaned.isdigit(), int(cleaned) if cleaned.isdigit() else cleaned)


def marker_coordinates(markers):
    result = markers[['locus']].copy()
    if not {'chrom','position'}.issubset(markers):
        result['chrom'] = 'Index'
        result['x'] = np.arange(1,len(result)+1)
        return result, 'Marker index', [], []
    result[['chrom','x']] = markers[['chrom','position']]
    result['chrom'] = result.chrom.astype(str)
    chromosomes = sorted(result.chrom.unique(),key=chrom_key)
    if len(chromosomes) == 1:
        result['x'] = result.x.astype(float)/1e6
        return result, f'Chr {chromosomes[0]} position (Mb)', [], []
    centers, offset = [], 0
    result['x'] = result.x.astype(float)
    for name in chromosomes:
        flag = result.chrom.eq(name)
        left, right = result.loc[flag,'x'].agg(['min','max'])
        result.loc[flag,'x'] = result.loc[flag,'x']+offset
        centers.append((offset+(left+right)/2)/1e6)
        offset += right + max(1, (right-left)*.02)
    result['x'] /= 1e6
    return result, 'Chromosome', centers, chromosomes


class Run:
    def __init__(self, root, audit, pc, requested_env, locus):
        progress = json.loads((root/'progress.json').read_text())
        if progress['status'] != 'complete':
            raise ValueError('A completed statistical run is required.')
        self.root = root
        self.pc = pc
        self.audit = audit
        self.settings = json.loads((root/'prepared/settings.json').read_text())
        self.env = self.settings['environments']
        self.alpha = self.settings['alpha']
        if requested_env and requested_env not in self.env:
            raise ValueError(f'Unknown environment {requested_env!r}; choose one of {self.env}.')
        self.group = table(root/'prepared/group_design.tsv', dtype={'id':str})
        self.person = table(root/'prepared/individual_design.tsv', dtype={'id':str})
        self.markers = table(root/'prepared/marker_catalog.tsv.gz')
        self.coord, self.x_label, self.ticks, self.chr = marker_coordinates(self.markers)
        self.requested_env, self.locus = requested_env, locus
        self._cache = {}

    def read(self, name):
        if name not in self._cache:
            self._cache[name]=table(self.root/name)
        return self._cache[name]

    def association(self, method, pc=None, genomic=False):
        data = self.read(f'{method}_pc{pc or self.pc}/associations.tsv.gz')
        return data.merge(self.coord,on='locus',validate='many_to_one') if genomic else data

    def focus(self):
        whole = self.association('lfmm')
        ranked = whole[whole.q.notna()].copy()
        if self.requested_env:
            ranked = ranked[ranked.environment.eq(self.requested_env)]
        if self.locus:
            ranked = ranked[ranked.locus.eq(self.locus)]
        if not ranked.empty:
            choice = ranked.sort_values(['q','p_gc','locus','environment']).iloc[0]
            return choice.locus, choice.environment
        fallback = self.association('partial').dropna(subset=['q'])
        if self.requested_env:
            fallback = fallback[fallback.environment.eq(self.requested_env)]
        if self.locus:
            fallback = fallback[fallback.locus.eq(self.locus)]
        if not fallback.empty:
            choice = fallback.sort_values(['q','p','locus','environment']).iloc[0]
            return choice.locus, choice.environment
        if self.locus and self.locus not in set(self.markers.locus):
            raise ValueError(f'Unknown focal locus: {self.locus}')
        return self.locus or str(self.markers.locus.iloc[0]), self.requested_env or self.env[0]


def cohort(run):
    fig, (a,b) = figure('Cohort flow and environmental replication',2,width=9.1)
    if run.audit and (run.audit/'cohort_summary.json').exists():
        values = json.loads((run.audit/'cohort_summary.json').read_text())
        stages=['Registered','Retained','Climate complete','Pilot']
        counts=[values[k] for k in ('original_registered','retained','climate_complete_at_proxy','shared_pilot')]
    else:
        stages=['Model individuals','Coordinate groups']
        counts=[len(run.person),len(run.group)]
    a.barh(stages[::-1],counts[::-1],color=BLUE)
    for i,n in enumerate(counts[::-1]):
        a.text(n,i,f'  {n:,}',va='center')
    a.set(xlim=(0,max(counts)*1.2),xlabel='Count',title='Sample disposition')
    b.hist(run.group.n_individuals,bins=min(18,max(3,run.group.n_individuals.nunique())),color=TEAL)
    b.set(xlabel='Individuals per coordinate group',ylabel='Number of groups',title='Group support')
    return fig


def origin(run):
    source = Path(__file__).resolve().parent/'assets/world_countries_110m.geojson'
    polygons=[]
    for row in json.loads(source.read_text())['features']:
        geom=row.get('geometry')
        if geom and geom['type'] in ('Polygon','MultiPolygon'):
            parts = [geom['coordinates']] if geom['type']=='Polygon' else geom['coordinates']
            polygons.extend(part[0] for part in parts if part)
    fig, axes=figure('Geographic distribution of environmental proxy points',2,width=10.3,height=4.1)
    variable=run.requested_env or run.env[0]
    lon,lat=run.group.lon,run.group.lat
    asia=run.group.loc[lon.between(62,146)&lat.between(-13,57)]
    for ax,data,bounds,title in zip(axes,[run.group,asia],
                       [(-180,180,-61,85),(62,146,-13,57)],['Global extent','Asia detail']):
        ax.add_collection(PolyCollection(polygons,facecolor='#edf2f4',edgecolor='#b4c0c9',linewidth=.30))
        scatter=ax.scatter(data.lon,data.lat,s=10+2*data.n_individuals,c=data[variable],cmap='viridis',
                           vmin=run.group[variable].min(),vmax=run.group[variable].max(),
                           linewidth=.45,edgecolor='white')
        ax.set(xlim=bounds[:2],ylim=bounds[2:],xlabel='Longitude (°)',ylabel='Latitude (°)',title=title)
        ax.set_aspect('equal',adjustable='box')
    fig.colorbar(scatter,ax=axes,shrink=.72,label=variable.upper())
    for count in sorted(set(np.percentile(run.group.n_individuals,[20,60,95]).round().astype(int))):
        axes[0].scatter([],[],s=10+2*count,fc='white',ec=BLUE,label=str(count))
    axes[0].legend(title='Individuals / point',loc='lower left',fontsize=7,ncol=2)
    return fig


def environment(run):
    fig, axes=figure('Environment coverage and collinearity',2,width=10,height=4.7)
    data=run.group[run.env]
    standardized=(data-data.mean())/data.std().replace(0,np.nan)
    axes[0].boxplot([standardized[k].dropna() for k in run.env],patch_artist=True,boxprops={'facecolor':'#b1d9d1'})
    axes[0].set_xticks(range(1,len(run.env)+1),[x.upper() for x in run.env],rotation=30,ha='right')
    axes[0].set(ylabel='Standardized group value',title='Environmental coverage')
    corr=data.corr(method='spearman')
    im=axes[1].imshow(corr,vmin=-1,vmax=1,cmap='RdBu_r')
    for i,j in np.ndindex(corr.shape):
        value=corr.iat[i,j]
        axes[1].text(j,i,f'{value:.2f}',ha='center',va='center',fontsize=8,color='white' if abs(value)>.65 else '#183047')
    for set_ticks in (axes[1].set_xticks, axes[1].set_yticks):
        set_ticks(range(len(run.env)),[x.upper() for x in run.env])
    axes[1].set_title('Spearman correlation')
    fig.colorbar(im,ax=axes[1],shrink=.76)
    return fig


def structure(run):
    fig, (a,b)=figure('SV population structure and explained variation',2,width=9.5)
    v=run.requested_env or run.env[0]
    x=run.person
    scatter=a.scatter(x.PC1,x.PC2,c=x[v],cmap='viridis',s=17,alpha=.72,linewidth=0)
    a.set(xlabel='SV PC1',ylabel='SV PC2',title='Individual scores')
    fig.colorbar(scatter,ax=a,label=v.upper(),shrink=.84)
    eigen=run.read('prepared/pca_eigenvalues.tsv').head(15)
    b.bar(eigen.component,eigen.fraction_total*100,color=TEAL)
    b.set(xlabel='Principal component',ylabel='Variance explained (%)',title='Scree profile')
    b.set_xticks(eigen.component)
    return fig


def callability(run):
    fig, axes=figure('Genotype callability and tested marker sets',2,width=9.7)
    n=run.markers
    keys=('pca_variable','rda_complete_group_variable','lfmm_complete_variable')
    axes[0].barh(['PCA variable','RDA eligible','LFMM2 eligible'],[n[x].sum() for x in keys],color=[BLUE,TEAL,GOLD])
    axes[0].set(xlabel='SV allele columns',title='Method-specific marker scope')
    path=run.audit/'retained_sample_alignment.tsv' if run.audit else None
    if path and path.exists():
        data=table(path)
        axes[1].hist([data.GT_call_rate.dropna(),data.DP_GQ_rate.dropna()],bins=np.linspace(0,1,23),
                     color=[BLUE,TEAL],alpha=.7,label=['Complete GT','DP/GQ-eligible GT'])
        axes[1].axvline(.5,color=RED,ls='--',lw=.9,label='Upstream DP/GQ threshold')
        axes[1].set(xlabel='Fraction of panel markers',ylabel='Individuals',title='Upstream retained cohort')
        axes[1].legend(fontsize=8)
    else:
        m=run.read('prepared/group_frequency_all.tsv.gz').drop(columns='id')
        axes[1].hist(m.notna().mean(axis=1),bins=12,color=TEAL)
        axes[1].set(xlabel='Estimable marker fraction',ylabel='Groups',title='Group-frequency availability')
    return fig


def scans(run,method):
    data=run.association(method,genomic=True)
    pcol='p_gc' if method=='lfmm' else 'p'
    title='LFMM2 calibrated association scan' if method=='lfmm' else 'Partial rank association scan'
    n=len(run.env)
    fig, axes=figure(f'{title} · PC{run.pc}',cols=1 if n==1 else 2,rows=(n+1)//2,width=10.4)
    for ax,var in zip(axes,run.env):
        s=data[data.environment.eq(var)&data[pcol].notna()]
        for i,(_,g) in enumerate(s.groupby('chrom',sort=False)):
            ax.scatter(g.x,plog(g[pcol]),s=7,color=(BLUE,TEAL)[i%2],alpha=.65,rasterized=True)
        hit=s[s.q.lt(run.alpha)]
        ax.scatter(hit.x,plog(hit[pcol]),s=14,facecolors='none',edgecolors=RED,linewidths=.85)
        ax.set(xlabel=run.x_label,ylabel='−log₁₀(P)',title=f'{var.upper()}  |  {len(s):,} tested · {len(hit):,} discoveries')
        if run.ticks:
            ax.set_xticks(run.ticks,run.chr,rotation=90,fontsize=7)
    for ax in axes[n:]:
        ax.axis('off')
    return fig


def qq(run):
    data=run.association('lfmm')
    diag=run.read(f'lfmm_pc{run.pc}/diagnostics.tsv').set_index('environment')
    n=len(run.env)
    fig, axes=figure(f'LFMM2 calibration · PC{run.pc}',cols=1 if n==1 else 2,rows=(n+1)//2,width=10)
    for ax,var in zip(axes,run.env):
        m=0
        for label,f,color in [('Nominal','p_ols',BLUE),('Calibrated','p_gc',TEAL)]:
            y=plog(np.sort(data.loc[data.environment.eq(var),f].dropna().to_numpy()))
            if len(y):
                x=plog((np.arange(len(y))+.5)/len(y))
                ax.plot(x,y,color=color,label=label,lw=1.2)
                m=max(m,float(y.max()),float(x.max()))
        ax.plot([0,m],[0,m],ls='--',lw=.65,color=GREY)
        row=diag.loc[var]
        ax.set(title=f'{var.upper()}  |  GC λ = {row.gc_lambda:.2f}',xlabel='Expected −log₁₀(P)',ylabel='Observed −log₁₀(P)')
        ax.legend(fontsize=8)
    for ax in axes[n:]:
        ax.axis('off')
    return fig


def sensitivity(run):
    fig, axes=figure('Sensitivity to SV structure adjustment',2,width=9.5,height=4.1)
    r=run.read('summary/rda_comparison.tsv').set_index('pc_count').reindex(PCS)
    f=run.read('summary/lfmm_comparison.tsv').pivot(index='environment',columns='pc_count',values='significant').reindex(run.env)
    f.plot(kind='bar',color=[BLUE,TEAL,GOLD],ax=axes[0])
    axes[0].set(xlabel='',ylabel='Significant locus–environment tests',title='LFMM2 discoveries at fixed K')
    axes[0].tick_params(axis='x',rotation=30)
    axes[0].legend([f'PC{x}' for x in PCS],fontsize=8)
    axes[1].plot(PCS,r.global_p,marker='o',color=BLUE,lw=1.3)
    axes[1].axhline(run.alpha,ls='--',color=RED,lw=.8)
    axes[1].set(xticks=PCS,xticklabels=[f'PC{x}' for x in PCS],ylabel='RDA overall permutation P',
                title='Partial RDA global test',ylim=(0,min(1,max(.12,1.18*r.global_p.max()))))
    return fig


def rda_ordination(run):
    prefix=f'rda_pc{run.pc}'
    scores=run.read(f'{prefix}/site_scores.tsv')
    arrows=run.read(f'{prefix}/environment_arrows.tsv').set_index('term')
    axes_tests=run.read(f'{prefix}/axes.tsv')
    global_fit=run.read(f'{prefix}/global.tsv').iloc[0]
    fig, (a,b)=figure(f'Partial RDA · PC{run.pc} · global P = {global_fit.global_p:.3g}',2,width=10.2,height=4.35)
    names=axes_tests.axis.tolist()
    shares=100*axes_tests.inertia/axes_tests.inertia.sum()*global_fit.constrained_fraction
    coords=scores.merge(run.group[['id','n_individuals']],left_on='group',right_on='id',validate='one_to_one')
    first=names[0]
    second=names[1] if len(names)>1 else None
    y=coords[second] if second else np.zeros(len(coords))
    a.scatter(coords[first],y,s=12+1.6*coords.n_individuals,color=BLUE,alpha=.72)
    a.axhline(0,color=GREY,lw=.6); a.axvline(0,color=GREY,lw=.6)
    if second:
        vectors=arrows[[first,second]].to_numpy()
        extent=np.asarray([coords[first].abs().max(),coords[second].abs().max()])
        maxima=np.abs(vectors).max(axis=0)
        if (maxima>0).any():
            scale=.66*np.min(extent[maxima>0]/maxima[maxima>0])
            for label,(x,yv) in zip(arrows.index,vectors*scale):
                a.annotate('',xy=(x,yv),xytext=(0,0),arrowprops={'arrowstyle':'->','color':RED,'lw':1})
                a.annotate(str(label).upper(),xy=(x,yv),xytext=(4,4),textcoords='offset points',fontsize=8,color=RED)
    a.set(xlabel=f'{first} ({shares.iloc[0]:.2f}% total inertia)',
          ylabel=f'{second} ({shares.iloc[1]:.2f}% total inertia)' if second else '',
          title='Group scores and environmental vectors')
    b.bar(names,shares,color=TEAL)
    for i,(amount,q) in enumerate(zip(shares,axes_tests.q)):
        b.annotate(f'q={q:.2g}',(i,amount),xytext=(0,4),textcoords='offset points',ha='center',fontsize=8)
    b.set(ylabel='Total inertia (%)',title='Constrained axes',ylim=(0,max(shares)*1.25))
    return fig


def rda_loadings(run):
    out=run.read(f'rda_pc{run.pc}/locus_loadings.tsv.gz').merge(run.coord,on='locus',validate='one_to_one')
    axes_name = run.read(f'rda_pc{run.pc}/axes.tsv').axis.tolist()
    fig, (a,b)=figure(f'RDA locus contributions and marginal tests · PC{run.pc}',2,width=9.8)
    first=axes_name[0]
    a.scatter(out.x,out[first],s=8,c=BLUE,alpha=.5,rasterized=True)
    hit=out[out.candidate.astype(str).str.lower().isin(['true','1'])]
    a.scatter(hit.x,hit[first],s=16,fc='none',ec=RED)
    a.set(xlabel=run.x_label,ylabel=f'{first} species score',title=f'{len(hit):,} candidates passed the RDA screen')
    if run.ticks:
        a.set_xticks(run.ticks,run.chr,rotation=90,fontsize=7)
    marginal=run.read(f'rda_pc{run.pc}/marginal_terms.tsv')
    b.barh(marginal.environment.str.upper(),plog(marginal.p),color=TEAL)
    b.axvline(plog([run.alpha])[0],ls='--',color=RED,lw=.8)
    b.set(xlabel='−log₁₀(marginal P)',title='Environment terms conditional on the others')
    return fig


def evidence(run):
    fig, axes=figure(f'Cross-method evidence and testability · PC{run.pc}',2,width=9.6,height=4.3)
    rank=run.association('partial')
    lfmm=run.association('lfmm')
    frame=pd.DataFrame(index=run.env)
    frame['Partial rank']=rank.groupby('environment').q.count()
    frame['LFMM2']=lfmm.groupby('environment').q.count()
    frame.plot.barh(ax=axes[0],color=[BLUE,TEAL])
    axes[0].set(xlabel='Tested allele–environment pairs',title='Per-environment testability')
    paired=rank[['locus','environment','rho']].merge(lfmm[['locus','environment','statistic']],on=['locus','environment'],validate='one_to_one').dropna()
    for i,(env,data) in enumerate(paired.groupby('environment',sort=False)):
        axes[1].scatter(data.rho,data.statistic,s=8,alpha=.38,label=env.upper(),rasterized=True)
    axes[1].axhline(0,lw=.6,color=GREY); axes[1].axvline(0,lw=.6,color=GREY)
    axes[1].set(xlabel='Partial rank ρ',ylabel='LFMM2 signed t',title=f'Matched marker statistics · {len(paired):,} pairs')
    if len(paired):
        axes[1].legend(ncol=2,fontsize=7)
    return fig


def focal(run):
    locus, variable=run.focus()
    cols=['id',locus]
    freqs=pd.read_csv(run.root/'prepared/group_frequency_all.tsv.gz',sep='\t',usecols=cols,dtype={'id':str})
    data=run.group.merge(freqs,on='id',validate='one_to_one').dropna(subset=[locus])
    fig, (a,b)=figure(f'Focal locus diagnostic · {locus} · {variable.upper()}',2,width=9.7,height=4.0)
    x=data[variable].to_numpy()
    y=data[locus].to_numpy()
    a.scatter(x,y,s=12+1.6*data.n_individuals,c=BLUE,alpha=.75)
    a.set(xlabel=variable.upper(),ylabel='Observed group ALT frequency',title=f'{len(data)} groups with estimable frequency')
    terms=[f'PC{i}' for i in range(1,run.pc+1)]
    if run.settings['adjust_geography']:
        terms+=['lon','lat']
    if len(data)>len(terms)+2:
        design=np.column_stack((np.ones(len(data)),data[terms].to_numpy()))
        xy=np.column_stack((rankdata(x),rankdata(y)))
        residuals=xy-design@np.linalg.lstsq(design,xy,rcond=None)[0]
        b.scatter(*residuals.T,s=18,c=TEAL,alpha=.72)
    b.set(xlabel='Environmental rank residual',ylabel='Frequency rank residual',title=f'Rank residuals after PC{run.pc} adjustment')
    return fig


def density(run):
    fig,(a,b)=figure('Regional structural variant catalog',2,width=9.5)
    data=run.markers
    if {'ref','alt','position'}.issubset(data):
        d=data[np.isfinite(data.position)&data.ref.notna()&data.alt.notna()].copy()
        a.hist(d.position/1e6,bins=min(55,max(12,len(d)//18)),color=TEAL)
        a.set(xlabel='Position (Mb; pooled if multiple contigs)',ylabel='Allele columns per bin',title='Catalog coordinate density')
        delta=d.alt.str.len()-d.ref.str.len()
        sizes=pd.Series({'ALT longer':(delta>0).sum(),'ALT shorter':(delta<0).sum(),'Equal length':(delta==0).sum()})
        b.barh(sizes.index,sizes,color=[BLUE,TEAL,GOLD])
        b.set(xlabel='Allele columns',title='Encoded allele length differences')
    else:
        a.bar(['Observed input'],[len(data)],color=TEAL)
        a.set(ylabel='Allele columns',title='Input size')
        b.axis('off')
    return fig


def ml(run):
    scores=run.read('ml/metrics.tsv')
    predictions=run.read('ml/predictions.tsv')
    target=run.requested_env or run.env[0]
    fig, axes=figure('Spatial cross-validation and incremental prediction error',2,2,width=10.4,height=7.55)
    score=scores.pivot(index='environment',columns='model',values='skill_vs_mean').reindex(run.env)
    score.reindex(columns=MODELS).plot(kind='bar',ax=axes[0],color=MODEL_COLORS)
    axes[0].axhline(0,color=GREY,lw=.6)
    axes[0].set(xlabel='',ylabel='Squared-error skill vs training mean',title='Held-block prediction skill')
    axes[0].legend(axes[0].containers,MODEL_NAMES,fontsize=7,ncol=2)
    sl=predictions[predictions.environment.eq(target)]
    vals=sl[['truth','prediction']].to_numpy()
    span=(np.nanmin(vals),np.nanmax(vals))
    axes[1].plot(span,span,ls='--',lw=.8,color=GREY)
    for model,label,color in zip(MODELS,MODEL_NAMES,MODEL_COLORS):
        frame=sl[sl.model.eq(model)]
        axes[1].scatter(frame.truth,frame.prediction,s=13,c=color,alpha=.65,label=label)
    axes[1].set(xlabel=f'Observed {target.upper()}',ylabel=f'Held-out predicted {target.upper()}',title='Observed versus held-out prediction')
    wide=predictions.assign(ae=(predictions.truth-predictions.prediction).abs()).pivot(
        index=['group','environment'],columns='model',values='ae')
    gain=wide.geography-wide.geography_sv
    target_scale=predictions.groupby('environment').truth.std().replace(0,np.nan)
    axes[2].boxplot([gain.xs(key,level='environment').to_numpy()/target_scale[key] for key in run.env])
    axes[2].set_xticks(range(1,len(run.env)+1),[x.upper() for x in run.env],rotation=20)
    axes[2].axhline(0,ls='--',lw=.7,color=GREY)
    axes[2].set(ylabel='Absolute-error gain (target SDs)',title='Paired per-group absolute error gain')
    fits=run.read('ml/folds.tsv')
    count=fits.groupby('holdout').size()
    axes[3].hist(count,bins=np.arange(.5,count.max()+1.5),color=TEAL)
    axes[3].set(xlabel='Coordinate groups per holdout block',ylabel='Blocks',title='Spatial holdout support')
    return fig


def marginal_statistics(run):
    env=run.requested_env or run.env[0]
    one=run.association('partial')
    two=run.association('lfmm')
    merged=one.loc[one.environment.eq(env),['locus','rho','q']].merge(
        two.loc[two.environment.eq(env),['locus','statistic','q']],
        on='locus',validate='one_to_one',suffixes=('_rank','_lfmm')).dropna()
    fig=plt.figure(figsize=(7.9,6.4))
    fig.suptitle(f'Matched statistics and their marginal distributions · {env.upper()} · PC{run.pc}',
                 fontsize=13,weight='bold')
    gs=fig.add_gridspec(2,2,width_ratios=[4,1],height_ratios=[1,4])
    scatter=fig.add_subplot(gs[1,0])
    xhist=fig.add_subplot(gs[0,0],sharex=scatter)
    yhist=fig.add_subplot(gs[1,1],sharey=scatter)
    selected=merged.q_rank.lt(run.alpha)|merged.q_lfmm.lt(run.alpha)
    scatter.scatter(merged.rho,merged.statistic,s=11,c=np.where(selected,RED,BLUE),alpha=.63,rasterized=True)
    scatter.axhline(0,c=GREY,lw=.6)
    scatter.axvline(0,c=GREY,lw=.6)
    scatter.set(xlabel='Partial rank ρ',ylabel='LFMM2 signed t',title=f'{len(merged)} matched allele–environment tests')
    xhist.hist(merged.rho,bins=23,color=TEAL)
    yhist.hist(merged.statistic,bins=23,orientation='horizontal',color=TEAL)
    xhist.tick_params(axis='x',labelbottom=False)
    yhist.tick_params(axis='y',labelleft=False)
    xhist.set(ylabel='Alleles'); yhist.set(xlabel='Alleles')
    return fig


def overlap(run):
    raw=run.read('summary/overlap.tsv')
    fig,axes=figure('Discovery overlap across PC specifications',2,width=9.1,height=4.0)
    for ax,method in zip(axes,('LFMM2','RDA')):
        part=raw[raw.method.eq(method)]
        vals=np.full((3,3),np.nan)
        for row in part.itertuples():
            i,j=PCS.index(row.pc_a),PCS.index(row.pc_b)
            vals[i,j]=vals[j,i]=row.jaccard
        im=ax.imshow(vals,vmin=0,vmax=1,cmap='Blues')
        for i,j in np.ndindex(vals.shape):
            if i!=j:
                value=vals[i,j]
                ax.text(j,i,f'{value:.2f}' if np.isfinite(value) else '–',ha='center',va='center',
                        color='white' if value>.55 else BLUE)
        labels=[f'PC{v}' for v in PCS]
        ax.set_xticks(range(3),labels); ax.set_yticks(range(3),labels)
        ax.set_title(f'{method} · '+('allele–environment pairs' if method=='LFMM2' else 'unique alleles'))
    fig.colorbar(im,ax=axes,shrink=.73,label='Jaccard')
    return fig


CORE = {
    '01_cohort_flow':cohort, '02_origins_map':origin, '03_environment':environment,
    '04_sv_pca':structure, '05_callability':callability, '06_partial_rank_scan':lambda r: scans(r,'partial'),
    '07_lfmm_scan':lambda r: scans(r,'lfmm'), '08_lfmm_qq':qq, '09_pc_sensitivity':sensitivity,
    '10_rda_ordination':rda_ordination, '11_rda_loadings':rda_loadings, '12_cross_method':evidence,
    '13_focal_sv':focal, '14_variant_catalog':density, '15_ml_spatial_cv':ml,
    '16_marginal_statistics':marginal_statistics, '17_pc_overlap':overlap,
}
