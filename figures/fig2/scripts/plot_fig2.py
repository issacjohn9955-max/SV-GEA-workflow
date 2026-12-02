#!/usr/bin/env python3
"""Render independent Fig. 2 panels from the frozen group table and WorldClim."""
import argparse, json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import gaussian_kde

ROOT=Path(__file__).resolve().parents[3]; HERE=Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/'tests')]
from figures.shared.contract import APPEARANCE, ASSETS, CLIMATE, ENV, FROZEN_GROUPS, UNIT
from check_climate import compare
V = ENV
UNITS = [UNIT[v] for v in V]
COLORS = [CLIMATE[v] for v in V]
LABELS = [v.upper() for v in V]
plt.rcParams.update(APPEARANCE['matplotlib'] | {'font.size': 9})
def save(fig, name, folder):
    fig.savefig(folder/f'{name}.png',dpi=600,bbox_inches='tight'); fig.savefig(folder/f'{name}.pdf',bbox_inches='tight'); plt.close(fig)
def load(layer,rasters):
    with Image.open(rasters/f'wc2.1_5m_{layer}.tif') as im:
        a=np.asarray(im).astype('float32'); nodata=float(str(im.tag_v2.get(42113,'-9999')).strip('\x00'))
    a[(a < -1e25)|(a == -9999)|(a == nodata)]=np.nan
    return a
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=HERE)
    parser.add_argument('--rasters', type=Path, default=os.getenv('SV_WORLDCLIM_RASTERS'))
    args = parser.parse_args()
    if args.rasters is None:
        parser.error('Supply --rasters or set SV_WORLDCLIM_RASTERS.')
    for name in ('data', 'output', 'validation'):
        (args.out / name).mkdir(parents=True, exist_ok=True)
    data, output, validation_dir = (args.out / name for name in ('data', 'output', 'validation'))
    g=pd.read_csv(FROZEN_GROUPS,sep='\t'); assert len(g)==84 and g.block.nunique()==34 and g.n_samples.sum()==1505
    summary=pd.read_csv(ROOT/'final_panel/environment_group_summary.tsv',sep='\t',index_col=0)
    pear=g[V].corr(); spearman=g[V].corr(method='spearman'); expected=pd.read_csv(ROOT/'final_panel/environment_correlations.tsv',sep='\t',index_col=0); assert np.allclose(pear,expected)
    pear.to_csv(data/'pearson.tsv',sep='\t'); spearman.to_csv(data/'spearman.tsv',sep='\t')
    assert abs(np.max(np.abs(pear.values-np.eye(5)))-.3774)<.001 and abs(np.max(np.abs(spearman.values-np.eye(5)))-.423)<.002
    g[['group','lon','lat','block',*V]].to_csv(data/'group_values.tsv',sep='\t',index=False)
    extremes=pd.concat([pd.concat([g.nsmallest(3,v).assign(variable=v,tail='lowest'),g.nlargest(3,v).assign(variable=v,tail='highest')]) for v in V]); extremes[['variable','tail','group',*V]].to_csv(data/'extremes.tsv',sep='\t',index=False)
    layers={v:([f'bio_{int(v[3:])}'] if v.startswith('bio') else [f'{v}_{i:02d}' for i in range(1,13)]) for v in V}
    missing=[str(args.rasters/f'wc2.1_5m_{x}.tif') for x in sum(layers.values(),[]) if not (args.rasters/f'wc2.1_5m_{x}.tif').exists()]
    if not missing:
        validation=compare(FROZEN_GROUPS,args.rasters); (validation_dir/'raster_validation.json').write_text(json.dumps(validation,indent=2)+'\n'); assert validation['groups_failing']==0
    else: (validation_dir/'missing_rasters.txt').write_text('\n'.join(missing)+'\n')
    geo=json.loads((ASSETS/'china_provinces.geojson').read_text()); rings=[]
    for f in geo['features']:
        geom=f['geometry']; polys=geom['coordinates'] if geom['type']=='MultiPolygon' else [geom['coordinates']]
        for poly in polys:
            rings.extend(np.asarray(r) for r in poly)
    for i,v in enumerate(V):
        if any(not (args.rasters/f'wc2.1_5m_{x}.tif').exists() for x in layers[v]): continue
        a=load(layers[v][0],args.rasters)
        for layer in layers[v][1:]: a+=load(layer,args.rasters)
        a/=len(layers[v])*(86.4 if v=='srad' else 1)
        fig,ax=plt.subplots(figsize=(8,3.7)); ax.set_facecolor('#edf1f2'); cmap=LinearSegmentedColormap.from_list(v,['#f8f5e9',COLORS[i]]); cmap.set_bad('#edf1f2')
        lo,hi=np.nanpercentile(a,[2,98]); im=ax.imshow(a,extent=(-180,180,-90,90),origin='upper',cmap=cmap,vmin=lo,vmax=hi,interpolation='nearest',rasterized=True)
        ax.add_collection(LineCollection(rings,colors='#919a9b',linewidths=.3,zorder=3)); ax.scatter(g.lon,g.lat,s=10,c='#263943',edgecolor='white',linewidth=.55,zorder=4)
        ax.set(xlim=(-105,150),ylim=(-10,75),xlabel='Longitude',ylabel='Latitude',title=f'{LABELS[i]}  |  WorldClim 2.1'); ax.set_aspect('equal'); cb=fig.colorbar(im,ax=ax,orientation='horizontal',pad=.19,shrink=.68,extend='both'); cb.set_label(UNITS[i]); save(fig, 'A_'+v, output)
    fig,axes=plt.subplots(1,5,figsize=(11,3.8))
    rng=np.random.default_rng(42)
    for i,ax in enumerate(axes):
        x=g[V[i]].values; y=np.linspace(x.min(),x.max(),200); density=gaussian_kde(x)(y); density=density/density.max()*.32
        ax.fill_betweenx(y,0,density,color=COLORS[i],alpha=.55,lw=0); ax.boxplot(x,positions=[-.09],widths=.09,patch_artist=True,showfliers=False,boxprops={'facecolor':'white','color':'#34434a'},medianprops={'color':'#34434a'},whiskerprops={'color':'#34434a'},capprops={'color':'#34434a'})
        ax.scatter(rng.uniform(-.36,-.18,len(x)),x,s=9,color=COLORS[i],alpha=.7,edgecolors='white',linewidth=.25); ax.set(xlim=(-.4,.4),title=LABELS[i],ylabel=UNITS[i]); ax.set_xticks([])
    fig.suptitle('Environmental distributions across 84 groups',y=1.02); fig.tight_layout(); save(fig, 'B_raincloud', output)
    fig,ax=plt.subplots(figsize=(5,4.4)); mat=np.ma.masked_where(np.triu(np.ones((5,5),bool),1),pear.values); im=ax.imshow(mat,cmap='RdBu_r',vmin=-1,vmax=1)
    for i in range(5):
        for j in range(i+1): ax.text(j,i,f'{pear.iloc[i,j]:.2f}',ha='center',va='center',color='white' if abs(pear.iloc[i,j])>.6 else '#26343a')
    ax.set_xticks(range(5),LABELS,rotation=45,ha='right'); ax.set_yticks(range(5),LABELS); ax.set_title('Pearson correlation · 84 groups'); fig.colorbar(im,ax=ax,label='Pearson r',shrink=.8); save(fig, 'C_pearson', output)
    fig,ax=plt.subplots(figsize=(6,3)); vals=summary.loc[V,'vif_climate_only'].values; y=np.arange(5); ax.hlines(y,0,vals,color=COLORS,lw=2); ax.scatter(vals,y,color=COLORS,s=45,zorder=3); ax.axvline(5,color='#667077',ls='--',lw=1); [ax.text(x+.08,j,f'{x:.2f}',va='center') for j,x in enumerate(vals)]; ax.set(yticks=y,yticklabels=LABELS,xlim=(0,5.5),xlabel='Variance inflation factor',title='Climate variables only'); ax.invert_yaxis(); save(fig, 'D_vif', output)
    fig,axes=plt.subplots(1,5,figsize=(14,3.9))
    for i,ax in enumerate(axes):
        v=V[i]; rows=pd.concat([g.nsmallest(3,v),g.nlargest(3,v).sort_values(v)]); y=np.arange(6); vals=rows[v].to_numpy(); ax.barh(y,vals,color=COLORS[i],alpha=.78); ax.set_yticks(y,rows.group); ax.invert_yaxis(); ax.set_title(LABELS[i]); ax.set_xlabel(UNITS[i]); ax.set_xlim(0,vals.max()*1.35)
        for j,x in enumerate(vals): ax.text(x+vals.max()*.025,j,f'{x:.2f}',va='center',fontsize=7)
    fig.suptitle('Lowest and highest environmental groups',y=1.02); fig.tight_layout(); save(fig, 'E_extremes', output)
if __name__=='__main__': main()
