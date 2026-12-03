"""Regression checks for rolling climate, frozen identity, multiplicity and gates."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from environment import quarter_indices
from summarize import adjust, holm
from run import check_production, host_fingerprint, sha


def check():
    x=np.array([[19,4,3,2,1,5,6,7,8,10,15,20]],float)
    period,ties=quarter_indices(x,x)
    assert list(period[0,0])==[10,11,0]
    assert list(period[0,2])==[10,11,0]
    assert (ties==1).all()
    p=np.array([.002,.04,.8])
    expected=false_discovery_control(np.r_[p,1,1])[:3]
    np.testing.assert_allclose(adjust(p,5),expected)
    assert (adjust(p,5,"by")>=expected).all()
    np.testing.assert_allclose(holm(p,5),[.01,.16,1])
    cfg=Path(__file__).with_name("config.json")
    with tempfile.TemporaryDirectory() as d:
        receipt=Path(d)/"receipt.json"
        receipt.write_text(json.dumps(dict(status="approved",workflow_config_sha256=sha(cfg),
             destination_host_sha256=host_fingerprint(),development_host_sha256=host_fingerprint())))
        for auth in (False,True):
            try:
                check_production(cfg,receipt,auth)
            except ValueError:
                pass
            else:
                raise AssertionError("Production bypassed authorization or separate host")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--environment",type=Path,required=True)
    p.add_argument("--run",type=Path)
    p.add_argument("--combined",type=Path)
    a=p.parse_args()
    check()
    manifest=json.loads((a.environment/"manifest.json").read_text())
    assert (manifest["groups"],manifest["individuals"],manifest["environments"])==(84,1505,35)
    for name,value in manifest["sha256"].items():
        assert sha(a.environment/name)==value
    defined=pd.read_csv(a.environment/"variables.tsv",sep="\t")
    assert defined.category.nunique()==6
    if a.run and a.combined:
        verify_outputs(a.run,a.combined)
    print("PASS: circular quarter, environment and frozen roster scope, BH/BY/Holm, production gates and output evidence")


def verify_outputs(run, combined):
    engine=json.loads((run/"complete.json").read_text())
    assert engine["environment_tasks"]==35 and not engine["production"]
    assert all(sha(run/f"{key}.json")==value for key,value in engine["results"].items())
    receipt=json.loads((combined/"manifest.json").read_text())
    assert receipt["observed_family_alt"]==384 and receipt["cross_environment_total"]==13440
    assert not receipt["production"]
    association=pd.read_csv(combined/"associations.tsv.gz",sep="\t")
    assert association.environment.nunique()==35
    checks=association.query("method == 'group_spatial_GLS' and pc == 5 and k == 20")
    assert len(checks)>12000
    assert checks.inference_status.eq("exploratory_not_calibrated").all()
    for _,g in checks.groupby("environment",sort=False):
        np.testing.assert_allclose(g.q_environment_BH,adjust(g.p.to_numpy(),384))
    np.testing.assert_allclose(checks.q_all_BH,adjust(checks.p.to_numpy(),13440))
    decisions=pd.read_csv(combined/"environment_decisions.tsv",sep="\t")
    assert len(decisions)==35
    assert decisions.formal_acceptance.eq("not_evaluated_at_full_production_family").all()


if __name__=="__main__":
    main()
