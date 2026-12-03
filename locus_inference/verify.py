"""Check batch calculations against prior complete-sample inference and direct GLS."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cholesky
from scipy.stats import t

from scan import ENV, covariance_tests, distances, group_aggregation, group_batch, gram_latent, zscore
from methods import design_matrix, lfmm_tests


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--legacy",type=Path,required=True)
    a=ap.parse_args()
    y=np.load(a.legacy/"dosage_complete.npy",mmap_mode="r")
    y=y[:,::193][:,:180].astype(float)
    y-=y.mean(axis=0)
    meta=pd.read_csv(a.legacy/"individual_design.tsv",sep="\t",index_col="id")
    g=pd.read_csv(a.legacy/"group_design.tsv",sep="\t",index_col="id")
    _,inc=group_aggregation(meta,g)
    d=distances(g)
    spatial=.95*np.exp(-d/500)+.05*np.eye(len(d))
    env=zscore(meta[ENV].to_numpy())
    cov=meta[[f"PC{i}" for i in range(1,6)]+["lon","lat"]].to_numpy()
    u,_,_=gram_latent(y@y.T,np.column_stack((env,cov)),20)
    design=design_matrix(np.column_stack((env,cov,u[:,:20])))
    groups=inc.argmax(axis=1)
    previous=dict(lfmm_tests(design,y,groups,{"LFMM2_CR2":np.eye(len(d)),"LFMM2_spatial_500":spatial}))
    for name,p,b,h,df in covariance_tests(design,y,groups,spatial,np.arange(len(d))):
        for actual,expected in zip((p,b,h,df[:,None]),previous[name]):
            np.testing.assert_allclose(actual,expected,atol=1e-11,rtol=1e-9)
    # Direct single-locus GLS, leave three group contributions below the
    # 3-called threshold and use the exact restricted covariance.
    mask=np.ones(len(meta),dtype=bool)
    for q in range(3):
        idx=np.flatnonzero(groups==q)
        mask[idx[2:]]=False
    local=inc[mask]
    fixed=np.column_stack((cov,u[:,:20]))
    groupfit, reason=group_batch(y[mask,:1],env[mask],local,3,g,d,fixed[mask],np.array([.20]))
    assert reason=="eligible"
    pv,b,h,df,*_=groupfit
    ct=local.sum(axis=0)
    true=ct>=3
    w=(local[:,true]/ct[true]).T
    ex=w@env[mask]
    x=np.column_stack((np.ones(len(w)),ex,zscore(w@fixed[mask])))
    c=.65*np.exp(-d[np.ix_(true,true)]/750)+.35*np.eye(len(w))+np.diag(18/ct[true])
    c=(2*.175*(1-.175))*c+.025*np.eye(len(w))
    l=cholesky(c,lower=True)
    q=np.linalg.solve(l,x)
    yy=np.linalg.solve(l,w@y[mask,:1])
    estimate=np.linalg.lstsq(q,yy,rcond=None)[0]
    se=np.sqrt(np.sum((yy-q@estimate)**2)/df*np.diag(np.linalg.inv(q.T@q)))
    np.testing.assert_allclose(b[:,0],estimate[1:6,0],rtol=1e-8,atol=1e-11)
    np.testing.assert_allclose(pv[:,0],2*t.sf(abs(estimate[1:6,0]/se[1:6]),df),rtol=1e-8,atol=1e-11)
    print("PASS: complete-case CR2 and spatial equivalence on 180 real ALTs; direct missing-group GLS")


if __name__=="__main__":
    main()
