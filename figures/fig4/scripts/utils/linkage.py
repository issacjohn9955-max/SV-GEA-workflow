"""Local ALT-dosage LD for the complete-case LFMM marker set."""
import numpy as np
import pandas as pd
from common import require


def focal_ld(data, region, locus, subset=None):
    dose = data.dosage(region)
    gt = data.gt(locus)
    require(np.array_equal(dose[locus], (2 * gt.target / gt.ploidy).loc[dose.index]),
            "Focal dosage differs from frozen GT")
    if subset is not None:
        dose = dose.loc[subset]
    complete = dose.notna().astype(int)
    n = complete.T @ complete
    r2 = dose.corr(min_periods=3).pow(2).clip(0, 1)
    require(n.eq(len(dose)).all().all(), "Unexpected incomplete local LFMM dosage")
    return r2, n
