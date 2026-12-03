"""Small-sample cluster and spatial covariance estimators for fixed LFMM2 designs."""
import numpy as np
from scipy.linalg import cholesky, qr, solve_triangular
from scipy.stats import chi2, norm, t

from lfmm_diagnostics import zscore


def design_matrix(x):
    return np.column_stack((np.ones(len(x)), zscore(x)))


def fit(design, y):
    q, r = qr(design, mode="economic")
    if np.linalg.matrix_rank(r) != len(r):
        raise ValueError("Rank-deficient design")
    projection = q.T @ y
    beta = solve_triangular(r, projection)
    influence = solve_triangular(r, q.T)
    residual = y - q @ projection
    return q, beta, influence, residual


def cr2_weights(q, influence, groups):
    # A_g = (I - H_gg)^(-1/2) with the identity working covariance.
    # SVD on the thin local Q block avoids decomposing an n_g square matrix.
    clusters = [np.flatnonzero(groups == i) for i in range(groups.max()+1)]
    adjusted = np.zeros((len(influence), len(clusters), len(q)))
    for i, ix in enumerate(clusters):
        u, s, _ = np.linalg.svd(q[ix], full_matrices=False)
        if s[0] ** 2 >= 1 - 1e-10:
            raise ValueError("Cluster leverage prevents CR2 adjustment")
        local = influence[:, ix]
        adjusted[:, i, ix] = local + ((local @ u) * (1/np.sqrt(1-s*s)-1)) @ u.T
    return adjusted


def estimates(beta, variance, df):
    se = np.sqrt(np.maximum(variance, 0))
    stat = np.divide(beta, se, out=np.full_like(beta,np.nan), where=se > 0)
    p = 2*t.sf(abs(stat), df)
    half = t.ppf(.975, df)*se
    return p, beta, half, df


def lfmm_tests(design, y, groups, kernels):
    q, b, influence, e = fit(design, y)
    b, influence = b[1:6], influence[1:6]
    raw_df = len(y)-design.shape[1]
    var = np.sum(influence**2, axis=1)[:,None] * np.sum(e**2, axis=0)/raw_df
    raw = estimates(b, var, raw_df)
    yield "LFMM2_OLS", raw
    tsq = np.divide(b*b,var,out=np.full_like(b,np.nan),where=var>0)
    scale = np.nanmedian(tsq,axis=1)/chi2.ppf(.5,1)
    yield "LFMM2_GC", (chi2.sf(tsq/scale[:,None],1), b, norm.ppf(.975)*np.sqrt(var*scale[:,None]), np.inf)
    adjusted = cr2_weights(q, influence, groups)
    score = np.stack([adjusted[:,i,groups==i] @ e[groups==i]
                      for i in range(groups.max()+1)],axis=1)
    for name, kernel in kernels.items():
        variance = np.sum(score * (kernel@score), axis=1)
        # Moment-match the full quadratic form after removing fixed effects.
        # For CR2 with identity K this is standard Satterthwaite with target I.
        # For spatial HAC this is a working-independence df approximation.
        root = cholesky(kernel, lower=True)
        weighted = root.T @ adjusted
        projected = weighted - (weighted@q)@q.T
        cov = projected @ projected.transpose(0,2,1)
        df = np.trace(cov,axis1=1,axis2=2)**2/np.sum(cov**2,axis=(1,2))
        yield name, estimates(b, variance, df[:,None])


def gls_test(env, fixed, group_y, covariances, maf_bin):
    design = np.column_stack((np.ones(len(env)),env,zscore(fixed)))
    ps = np.empty((5,group_y.shape[1]))
    beta, half = np.empty_like(ps),np.empty_like(ps)
    df = len(env)-design.shape[1]
    for i,cov in enumerate(covariances):
        cols = maf_bin == i
        if not np.any(cols):
            continue
        lower = cholesky(cov,lower=True)
        x = solve_triangular(lower,design,lower=True)
        y = solve_triangular(lower,group_y[:,cols],lower=True)
        _,b,w,e = fit(x,y)
        var = np.sum(w[1:6]**2,axis=1)[:,None]*np.sum(e**2,axis=0)/df
        ps[:,cols],beta[:,cols],half[:,cols],_ = estimates(b[1:6],var,df)
    return ps, beta, half, df


def conditional_score(env, fixed, group_y, kernel):
    # Reverse regression of the tested climate on the other climates and
    # fixed nuisance predictors under a separable Gaussian climate model.
    # Studentization estimates the conditional scale within each replicate.
    design = np.column_stack((np.ones(len(env)),env,zscore(fixed)))
    p = np.empty((5,group_y.shape[1]))
    beta = np.empty_like(p)
    lower = cholesky(kernel,lower=True)
    white_design = solve_triangular(lower,design,lower=True)
    df = len(env)-design.shape[1]
    for j in range(5):
        col = j+1
        nuisance = np.delete(design,col,axis=1)
        q, _ = qr(nuisance, mode="economic")
        a = group_y-q@(q.T@group_y)
        x = design[:,col]
        num = x@a
        contrast = lower.T@a
        var = np.sum(contrast**2,axis=0)
        wq, _ = qr(np.delete(white_design,col,axis=1),mode="economic")
        wx = white_design[:,col].copy()
        wx -= wq@(wq.T@wx)
        r2 = np.divide(num*num,var*np.sum(wx**2),out=np.full_like(num,np.nan),where=var>0)
        statistic = np.sqrt(df*r2/np.maximum(1-r2,1e-15))
        p[j] = 2*t.sf(statistic,df)
        beta[j] = num/np.sum((x-q@(q.T@x))**2)
    return p,beta,np.full_like(p,np.nan),df
