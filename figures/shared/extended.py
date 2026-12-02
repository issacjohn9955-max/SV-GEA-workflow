"""Optional figures that consume explicitly supplied research or synthetic tables."""
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle

from .core import BLUE, TEAL, RED, GOLD, GREY, figure, plog, table, chrom_key


def sampling(folder):
    v=table(folder/'sampling_sites.tsv')
    fig,(a,b)=figure('Verified sampling sites and region counts',2,width=9.6)
    for name,g in v.groupby('region',sort=True):
        a.scatter(g.lon,g.lat,s=10+2*g['n'],label=name,alpha=.8)
    a.set(xlabel='Longitude (°)',ylabel='Latitude (°)',title='Sites within submitted regions')
    if v.region.nunique()<=12:
        a.legend(fontsize=7)
    counts=v.groupby('region')['n'].sum().nlargest(20).sort_values()
    b.barh(counts.index,counts,color=TEAL)
    b.set(xlabel='Individuals',title='Region totals')
    return fig


def pca(folder):
    v=table(folder/'matched_pca.tsv')
    if v['sample'].duplicated().any():
        raise ValueError('The matched PCA table must contain one row per sample.')
    fig,axes=figure('Paired marker-set PCA and climate zones',2,width=9.8)
    for ax,stem,label in zip(axes,['sv','snp'],['SV','SNP']):
        for zone,g in v.groupby('zone',sort=True):
            ax.scatter(g[f'{stem}_pc1'],g[f'{stem}_pc2'],s=20,alpha=.75,label=zone)
        ax.set(xlabel=f'{label} PC1',ylabel=f'{label} PC2',title=f'{label} structure')
    axes[1].legend(fontsize=8)
    return fig


def ancestry(folder):
    edges=table(folder/'tree_edges.tsv')
    v=table(folder/'ancestry.tsv').sort_values('order')
    clusters=[x for x in v if x.startswith('K') and x[1:].isdigit()]
    proportions=v[clusters].to_numpy(float)
    if not clusters or not len(v) or not np.allclose(proportions.sum(axis=1),1,atol=1e-4):
        raise ValueError('Ancestry columns K1, K2, ... must sum to one per sample.')
    if v.order.duplicated().any() or v['sample'].duplicated().any() or (proportions<0).any():
        raise ValueError('Unique tree tip order and nonnegative ancestry are required.')
    fig,axes=figure('Tree and aligned ancestry proportions',2,width=9.6,height=5.2)
    for row in edges.itertuples():
        axes[0].plot([row.x0,row.x1],[row.y0,row.y1],c=BLUE,lw=.7)
    bottom=np.zeros(len(v))
    for name in clusters:
        axes[1].barh(v.order,v[name],left=bottom,height=.74,label=name)
        bottom+=v[name].to_numpy()
    for ax in axes:
        ax.set_ylim(v.order.min()-1,v.order.max()+1)
    axes[1].set(xlim=(0,1),xlabel='Ancestry fraction',title='Matched sample order')
    axes[1].set_yticks([])
    axes[0].set(xlabel='Tree distance',title='Supplied tree layout')
    if len(v)<=35:
        axes[0].set_yticks(v.order,v['sample'],fontsize=6)
    axes[1].legend(ncol=3,fontsize=8)
    return fig


def region(folder):
    assoc=table(folder/'regional_association.tsv')
    genes=table(folder/'regional_features.tsv')
    ld=table(folder/'regional_ld.tsv')
    labels=pd.Index(pd.unique(pd.concat([ld.left,ld.right],ignore_index=True)))
    if ld.duplicated(['left','right']).any() or not ld.r2.between(0,1).all():
        raise ValueError('Regional LD must have unique pairs and r² in [0,1].')
    shape=pd.DataFrame(np.nan,index=labels,columns=labels)
    pairs=set(zip(ld.left,ld.right))
    for row in ld.itertuples():
        shape.loc[row.left,row.right]=row.r2
        if (row.right,row.left) not in pairs:
            shape.loc[row.right,row.left]=row.r2
    fig,axes=figure('Regional SV association, annotation and LD',2,2,width=10,height=7.1)
    for model,g in assoc.sort_values('position').groupby('model',sort=False):
        axes[0].scatter(g.position/1e6,plog(g.p),label=model,s=20,alpha=.8)
        axes[1].plot(g.position/1e6,g.estimate,marker='.',label=model)
    axes[0].legend(fontsize=8)
    axes[0].set(xlabel='Position (Mb)',ylabel='−log₁₀(P)',title='Regional association')
    axes[1].set(xlabel='Position (Mb)',ylabel='Effect estimate',title='Unconditional and conditional effect')
    for i,row in enumerate(genes.itertuples()):
        start,end=row.start/1e6,row.end/1e6
        axes[2].annotate('',xy=(end if row.strand=='+' else start,i),
                         xytext=(start if row.strand=='+' else end,i),
                         arrowprops={'arrowstyle':'->','lw':2,'color':BLUE})
    axes[2].set(xlim=(genes.start.min()/1e6,genes.end.max()/1e6),xlabel='Position (Mb)',title='Submitted features')
    axes[2].set_yticks(range(len(genes)),genes.label,fontsize=7)
    image=axes[3].imshow(shape,vmin=0,vmax=1,cmap='magma')
    axes[3].set(title='Genotype LD',xlabel='Local marker',ylabel='Local marker')
    if len(labels)<=12:
        axes[3].set_xticks(range(len(labels)),labels,fontsize=7,rotation=45)
        axes[3].set_yticks(range(len(labels)),labels,fontsize=7)
    fig.colorbar(image,ax=axes[3],label='r²')
    return fig


def fits(folder):
    v=table(folder/'fit_comparison.tsv')
    if (v.se<0).any():
        raise ValueError('Standard errors must be nonnegative.')
    fig,axes=figure('LFMM model-specification sensitivity',2,width=9.9,height=max(4,1+.23*len(v)))
    x=np.arange(len(v))[::-1]
    axes[0].errorbar(v.estimate,x,xerr=1.96*v.se,fmt='o',color=BLUE,capsize=2)
    axes[0].set_yticks(x,v.environment+'  ·  '+v.model,fontsize=8)
    axes[0].axvline(0,ls='--',color=GREY,lw=.8)
    axes[0].set(xlabel='Coefficient with 95% Wald interval',title='Same-locus effect estimates')
    if {'discoveries','tested'}.issubset(v):
        rates=v.assign(rate=100*v.discoveries/v.tested).pivot(index='environment',columns='model',values='rate')
        rates.plot.bar(ax=axes[1])
        axes[1].set(xlabel='',ylabel='Discoveries / tested (%)',title='Method-specific testing yield')
        axes[1].legend(fontsize=7)
    else:
        axes[1].axis('off')
    return fig


def validation(folder):
    v=table(folder/'external_validation.tsv')
    if not ((v.low<=v.estimate)&(v.estimate<=v.high)).all():
        raise ValueError('Validation intervals must contain their estimates.')
    pos=np.arange(len(v))[::-1]
    fig,(a,)=figure('Candidate replication and held-out effect estimates',width=8,height=max(3.4,len(v)*.32+1.7))
    a.errorbar(v.estimate,pos,xerr=[v.estimate-v.low,v.high-v.estimate],fmt='o',color=TEAL,capsize=3)
    a.axvline(0,ls='--',lw=.8,color=GREY)
    a.set_yticks(pos,[f'{n}  (n={c})' for n,c in zip(v.cohort,v.n)])
    a.set(xlabel='Effect estimate with submitted interval',ylabel='Cohort or held-out region')
    return fig


def scenarios(folder):
    v=table(folder/'scenario_evidence.tsv')
    if v.duplicated(['scenario','locus','environment']).any():
        raise ValueError('Expect one row per scenario, allele and environment.')
    u=v[v.q.lt(.05)]
    sets={k:set(zip(u.loc[u.scenario.eq(k),'locus'],u.loc[u.scenario.eq(k),'environment'])) for k in v.scenario.unique()}
    names=list(sets)
    union=np.asarray([[len(sets[a]|sets[b]) for b in names] for a in names])
    shared=np.asarray([[len(sets[a]&sets[b]) for b in names] for a in names])
    jac=np.divide(shared,union,out=np.full(shared.shape,np.nan),where=union>0)
    fig,(a,b)=figure('Scenario robustness and candidate overlap',2,width=10,height=4.6)
    im=a.imshow(jac,vmin=0,vmax=1,cmap='Blues')
    for i,j in np.ndindex(jac.shape):
        if np.isfinite(jac[i,j]):
            a.text(j,i,f'{jac[i,j]:.2f}',ha='center',va='center',color='white' if jac[i,j]>.56 else BLUE)
    a.set_xticks(range(len(names)),names,rotation=25,ha='right',fontsize=8)
    a.set_yticks(range(len(names)),names,fontsize=8)
    a.set_title('Jaccard · allele–environment pairs')
    fig.colorbar(im,ax=a,shrink=.72)
    counts=u.groupby(['scenario','environment']).size().unstack(fill_value=0)
    if not counts.empty:
        counts.reindex(names,fill_value=0).plot.bar(ax=b)
        b.legend(fontsize=7)
    b.set(xlabel='',ylabel='Discoveries at q < 0.05',title='Count by scenario and environment')
    return fig


def repeats(folder):
    v=table(folder/'te_enrichment.tsv')
    fig,(a,b)=figure('TE class composition and enrichment',2,width=10)
    if (v[['n_candidate','n_eligible']]<0).any().any() or (v.n_candidate>v.n_eligible).any():
        raise ValueError('Candidate counts must fit the submitted eligible background.')
    a.barh(v.family,v.n_eligible,color='#bacbd7',label='Eligible')
    a.barh(v.family,v.n_candidate,color=TEAL,label='Candidate')
    a.set(xlabel='Variants',title='Composition counts')
    a.legend(fontsize=8)
    b.scatter(v.odds_ratio,v.family,s=24+12*plog(v.q),color=np.where(v.q.lt(.05),RED,BLUE))
    b.axvline(1,ls='--',color=GREY,lw=.8)
    b.set(xlabel='Submitted odds ratio',title='Family enrichment')
    return fig


def circular(folder):
    g=table(folder/'genome_tracks.tsv',dtype={'chrom':str})
    names=sorted(g.chrom.unique(),key=chrom_key)
    lengths=g.groupby('chrom').end.max()
    total=float(lengths.sum())
    if not total>0 or (g.end<=g.start).any():
        raise ValueError('Track intervals require positive width.')
    tracks=g.track.unique()
    fig=plt.figure(figsize=(8,7))
    a=fig.add_subplot(projection='polar')
    a.set_theta_direction(-1); a.set_theta_offset(np.pi/2)
    offset=0
    gap=.06/len(names)
    for chrom in names:
        part=g[g.chrom.eq(chrom)]
        size=float(lengths[chrom])
        frac=.94*size/total
        a.text(2*np.pi*(offset+frac*.5),len(tracks)+1.15,chrom,ha='center',va='center',fontsize=7)
        for i,track in enumerate(tracks):
            d=part[part.track.eq(track)].sort_values('start')
            scale=max(g.loc[g.track.eq(track),'value'].max(),np.finfo(float).eps)
            width=(d.end-d.start)/size*frac*2*np.pi
            center=(offset+((d.start+d.end)/2)/size*frac)*2*np.pi
            a.bar(center,.67*d.value/scale,width=width,bottom=i+.38,color=[BLUE,TEAL,GOLD,RED][i%4],linewidth=0)
        offset+=frac+gap
    a.set_yticks([]);a.set_xticks([])
    a.set_ylim(0,len(tracks)+1.5)
    a.spines['polar'].set_visible(False)
    fig.suptitle('Circular genome tracks',fontsize=14,weight='bold')
    labels=[Rectangle((0,0),1,1,color=[BLUE,TEAL,GOLD,RED][i%4],label=t) for i,t in enumerate(tracks)]
    a.legend(handles=labels,loc='lower left',bbox_to_anchor=(.0,-.09),ncol=3,fontsize=8)
    return fig


def niche(folder):
    points=table(folder/'niche_points.tsv')
    null=table(folder/'niche_null.tsv')
    selected=null[null.kind.eq('observed')].statistic
    if len(selected)!=1 or null.kind.ne('observed').sum()==0:
        raise ValueError('Supply one observed and at least one null replicate.')
    fig,(a,b)=figure('Environmental niche overlap and null distribution',2,width=9.7)
    for name,g in points.groupby('cohort',sort=True):
        a.scatter(g.axis1,g.axis2,s=18,alpha=.58,label=name)
    a.legend(fontsize=8)
    a.set(xlabel='Environmental axis 1',ylabel='Environmental axis 2',title='Submitted niche space')
    b.hist(null.loc[null.kind.ne('observed'),'statistic'],bins=22,color=TEAL)
    b.axvline(selected.iloc[0],color=RED,lw=1.7,label='Observed')
    b.legend(fontsize=8)
    b.set(xlabel='Submitted overlap statistic',ylabel='Null replicates',title='Null comparison')
    return fig


def distances(folder):
    v=table(folder/'isolation.tsv')
    fig,axes=figure('Genetic distance, geography and environment',2,width=9.7)
    for a,field,label in zip(axes,['geo_km','environment_distance'],['Geographic distance (km)','Environmental distance']):
        for name,g in v.groupby('marker_set',sort=True):
            a.scatter(g[field],g.genetic_distance,s=16,alpha=.55,label=name)
        a.set(xlabel=label,ylabel='Genetic distance',title='Pairwise distances')
        a.legend(fontsize=8)
    return fig


def importance(folder):
    v=table(folder/'variable_importance.tsv')
    if v.duplicated(['model','environment']).any():
        raise ValueError('Expect one validated importance estimate per model and variable.')
    fig, (a,)=figure('Environmental variable contribution',width=8.4,height=4.6)
    values=v.pivot(index='environment',columns='model',values='importance')
    values.plot.barh(ax=a,color=[BLUE,TEAL,GOLD,RED][:len(values.columns)] if len(values.columns)<=4 else None)
    a.set(ylabel='',xlabel='Submitted importance on a common scale')
    a.legend(fontsize=8)
    return fig


def architecture(folder):
    data=table(folder/'architecture.tsv')
    fig,(a,)=figure('Example TE and SV architectures',width=10,height=max(3.8,data.track.nunique()*.53+2.0))
    if (data.end<=data.start).any():
        raise ValueError('Architecture intervals must have positive widths.')
    tracks=pd.Index(data.track.unique())
    for i,track in enumerate(tracks):
        rows=data[data.track.eq(track)]
        a.hlines(i,rows.start.min(),rows.end.max(),color=GREY,lw=.7)
        for j,row in enumerate(rows.itertuples()):
            a.add_patch(Rectangle((row.start,i-.18),row.end-row.start,.36,facecolor=[BLUE,TEAL,GOLD,RED][j%4]))
            a.annotate(row.label,((row.start+row.end)/2,i+.2),ha='center',va='bottom',fontsize=7)
    a.set_yticks(range(len(tracks)),tracks)
    a.set(xlim=(data.start.min(),data.end.max()),ylim=(-.5,len(tracks)-.15),xlabel='Relative locus position (bp)')
    return fig


def spectrum(folder):
    v=table(folder/'pangenome.tsv')
    if not v.frequency.between(0,1).all():
        raise ValueError('Frequencies must be in [0,1].')
    fig,(a,b)=figure('Pangenome variant spectrum',2,width=9.6)
    for name,g in v.groupby('variant_class',sort=True):
        a.hist(g.frequency,bins=np.linspace(0,1,16),histtype='step',label=name,lw=1.5)
    a.legend(fontsize=8)
    a.set(xlabel='Allele frequency',ylabel='Variants',title='Frequency spectra')
    counts=v.groupby('variant_class').size().sort_values()
    b.barh(counts.index,counts,color=TEAL)
    b.set(xlabel='Variants',title='Catalog composition')
    return fig


EXTENDED = {
    'E01_sampling_sites':(sampling,('sampling_sites.tsv',)),
    'E02_matched_pca':(pca,('matched_pca.tsv',)),
    'E03_tree_ancestry':(ancestry,('tree_edges.tsv','ancestry.tsv')),
    'E04_regional_context':(region,('regional_association.tsv','regional_features.tsv','regional_ld.tsv')),
    'E05_lfmm_specifications':(fits,('fit_comparison.tsv',)),
    'E06_external_validation':(validation,('external_validation.tsv',)),
    'E07_scenario_overlap':(scenarios,('scenario_evidence.tsv',)),
    'E08_te_enrichment':(repeats,('te_enrichment.tsv',)),
    'E09_circular_genome':(circular,('genome_tracks.tsv',)),
    'E10_niche_null':(niche,('niche_points.tsv','niche_null.tsv')),
    'E11_isolation':(distances,('isolation.tsv',)),
    'E12_variable_importance':(importance,('variable_importance.tsv',)),
    'E13_architecture':(architecture,('architecture.tsv',)),
    'E14_pangenome_spectrum':(spectrum,('pangenome.tsv',)),
}
