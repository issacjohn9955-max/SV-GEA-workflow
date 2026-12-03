"""Numerical receipts against direct dense CR2 and reverse-regression references."""
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import cholesky
from scipy.stats import t

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"parameter_selection"))
from methods import conditional_score, design_matrix, lfmm_tests


def verify_cr2(rng):
    groups = np.repeat(np.arange(12),np.arange(4,16))
    x = design_matrix(rng.normal(size=(len(groups),8)))
    y = rng.normal(size=(len(groups),11))
    inverse = np.linalg.inv(x.T@x)
    projection = np.eye(len(x))-x@inverse@x.T
    residual = projection@y
    betas = inverse@x.T@y
    scores = np.zeros((5,12,len(y)))
    for g in range(12):
        idx = np.flatnonzero(groups==g)
        eig, u = np.linalg.eigh(projection[np.ix_(idx,idx)])
        a = (u/np.sqrt(eig))@u.T
        scores[:,g,idx] = inverse[1:6]@x[idx].T@a
    v = np.sum((scores@residual)**2,axis=1)
    matrix = scores@projection@scores.transpose(0,2,1)
    df = np.trace(matrix,axis1=1,axis2=2)**2/np.sum(matrix**2,axis=(1,2))
    expected = 2*t.sf(abs(betas[1:6])/np.sqrt(v),df[:,None])
    p,b,_,tested_df = dict(lfmm_tests(x,y,groups,{"CR2":np.eye(12)}))["CR2"]
    for left,right in ((df[:,None],tested_df),(expected,p),(betas[1:6],b)):
        np.testing.assert_allclose(left,right,rtol=1e-10,atol=1e-12)


def verify_conditional(rng):
    n = 45
    cov = .8**abs(np.arange(n)[:,None]-np.arange(n))+.1*np.eye(n)
    l = cholesky(cov,lower=True)
    env = l@rng.normal(size=(n,5))
    fixed = rng.normal(size=(n,5))
    y = rng.normal(size=(n,10))
    p,_,_,df = conditional_score(env,fixed,y,cov)
    # Independent classical t test after whitening X and projecting out nuisance.
    for j in range(5):
        nuisance = np.column_stack((np.ones(n),np.delete(env,j,axis=1),fixed))
        for alt in range(y.shape[1]):
            residual = y[:,alt]-nuisance@np.linalg.lstsq(nuisance,y[:,alt],rcond=None)[0]
            contrast = cov@residual
            x = np.linalg.solve(l,np.column_stack((nuisance,contrast)))
            outcome = np.linalg.solve(l,env[:,j])
            b = np.linalg.lstsq(x,outcome,rcond=None)[0]
            mse = np.sum((outcome-x@b)**2)/df
            se = np.sqrt(mse*np.linalg.inv(x.T@x)[-1,-1])
            np.testing.assert_allclose(p[j,alt],2*t.sf(abs(b[-1])/se,df),rtol=1e-10,atol=1e-12)


if __name__ == "__main__":
    rng = np.random.default_rng(81023)
    verify_cr2(rng)
    verify_conditional(rng)
    print("PASS: dense CR2 covariance and Satterthwaite, Gaussian conditional reverse regression")
