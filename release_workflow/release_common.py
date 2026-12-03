"""Frozen PC5/K10 release inputs, policy and resource discovery."""
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"multi_environment"))
import run as engine

CONFIG=ROOT/"release_workflow/config.json"
INPUTS=ROOT/"release_workflow/inputs.json"
PRODUCTION_LABEL="PRODUCTION_EXPLORATORY"


def validate_config():
    cfg=json.loads(CONFIG.read_text())
    if cfg["schema"]!=1 or cfg["work_spec"]!=[5,10] or len(set(cfg["environments"]))!=35:
        raise ValueError("Unexpected PC5/K10 release contract")
    return cfg


def resources(out):
    cpu=len(os.sched_getaffinity(0))
    quota=Path("/sys/fs/cgroup/cpu.max")
    if quota.exists():
        amount,period=quota.read_text().split()
        if amount!="max":
            cpu=min(cpu,max(1,int(amount)//int(period)))
    mem=int(next(line.split()[1] for line in Path("/proc/meminfo").read_text().splitlines()
                 if line.startswith("MemAvailable:")))*1024
    limit=Path("/sys/fs/cgroup/memory.max")
    usage=limit.with_name("memory.current")
    if limit.is_file() and usage.is_file() and limit.read_text().strip()!="max":
        mem=min(mem,max(0,int(limit.read_text())-int(usage.read_text())))
    existing=next(p for p in (out,*out.parents) if p.exists())
    return {"cpu":cpu,"memory_bytes":mem,"free_bytes":shutil.disk_usage(existing).free}


def approval(cfg,auth,authorize, manifest, required):
    host=engine.host_fingerprint()
    development=cfg["development_host_sha256"]
    if host==development:
        if required:
            raise ValueError("Production cannot run on the development server")
        return "blocked_development_host"
    if not auth or not authorize:
        if required:
            raise ValueError("Production requires explicit authorization and the owner's receipt")
        return "requires_owner_authorization"
    receipt=json.loads(auth.read_text())
    expected={"status":"owner_authorized_exploratory","target_host_sha256":host,
              "config_sha256":engine.sha(CONFIG),"input_manifest_sha256":engine.sha(INPUTS)}
    if any(receipt.get(k)!=value for k,value in expected.items()) or not receipt.get("authorized_by"):
        raise ValueError("Production receipt does not bind this destination, configuration and data")
    if required and not manifest:
        raise ValueError("Verified inputs are required")
    return "authorized_exploratory"


def versions(rscript):
    package_names=("numpy","pandas","scipy","matplotlib","scikit-learn","Pillow")
    packages={name:importlib.metadata.version(name) for name in package_names}
    if not shutil.which(rscript):
        raise ValueError(f"Rscript unavailable: {rscript}")
    r=subprocess.check_output([rscript,"-e",
        'cat(R.version.string,"\n"); for(p in c("vegan","permute")) cat(p,as.character(packageVersion(p)),"\n")'],
        text=True)
    bcftools=shutil.which(os.environ.get("SV_BCFTOOLS","bcftools"))
    if not bcftools:
        raise ValueError("bcftools unavailable")
    bcf=subprocess.check_output([bcftools,"--version"],text=True).splitlines()[:2]
    return {"python":sys.version.split()[0],"python_packages":packages,"R":r.strip().splitlines(),"bcftools":bcf}


def get_paths(args,cfg,require_approval=False):
    files=json.loads(INPUTS.read_text())
    if args.mode=="production":
        policy=approval(cfg,args.receipt,args.authorize_production,files,require_approval)
    else:
        policy="nonproduction"
    paths={key: (args.environment if spec["root"]=="environment" else args.data_root)/spec["target"]
           for key,spec in files.items()}
    for name,p in paths.items():
        f=files[name]
        if not p.is_file() or p.stat().st_size!=f["bytes"] or engine.sha(p)!=f["sha256"]:
            raise ValueError(f"Missing or changed input {name}: {p}")
    env=pd.read_csv(paths["environment_groups"],sep="\t",index_col="group")
    definition=pd.read_csv(paths["environment_variables"],sep="\t")
    if definition.environment.tolist()!=cfg["environments"] or len(env)!=84 or env.block.nunique()!=34:
        raise ValueError("Expanded environment identities changed")
    meta=pd.read_csv(paths["individual"],sep="\t",index_col="id")
    sample=pd.read_csv(paths["sample_qc"],sep="\t")
    env_sample=pd.read_csv(paths["environment_individual"],sep="\t")
    if not (len(meta)==1505 and meta.index.is_unique and np.array_equal(meta.index,sample["sample"])
            and np.array_equal(meta.index,env_sample["sample"]) and np.array_equal(meta.group,sample.group)
            and np.array_equal(meta.group,env_sample.group)):
        raise ValueError("Frozen individual order or group differs")
    if not meta[["lon","lat","block"]].reset_index(drop=True).equals(
            env.loc[meta.group,["lon","lat","block"]].reset_index(drop=True)):
        raise ValueError("Frozen group coordinates or blocks differ")
    catalog=pd.read_csv(paths["catalog"],sep="\t",dtype={"chrom":str})
    audit=pd.read_csv(paths["audit"],sep="\t",dtype={"chrom":str})
    keys=["locus","chrom","position","alt_index"]
    panel=json.loads(paths["calls_receipt"].read_text())
    dose=np.load(paths["dosage"],mmap_mode="r")
    if (len(audit)!=79173 or dose.shape!=(79173,1505) or not catalog[keys].equals(audit[keys])
            or not catalog.locus.is_unique or panel["records"]!=79200
            or panel["panel_sha256"]!=cfg["panel_sha256"]):
        raise ValueError("Frozen ALT map or panel identity differs")
    pc=pd.read_csv(paths["group_pc"],sep="\t",index_col="id").loc[env.index]
    return paths,policy,env,definition,meta,audit,catalog,dose,pc


def work_receipt(args,cfg,paths,policy):
    host=resources(args.out)
    usable_memory=min(host["memory_bytes"],(int(args.memory_gib)*2**30 if args.memory_gib else host["memory_bytes"]))
    estimated_per_worker=cfg["resources"]["gib_per_worker"]
    workers=min(args.workers or cfg["resources"]["worker_cap"],host["cpu"],
                max(0,int((usable_memory/2**30-4)/estimated_per_worker)))
    if workers<1 or host["free_bytes"]<cfg["resources"]["min_disk_gib"][args.mode]*2**30:
        raise ValueError("Insufficient reported memory or disk for this mode")
    if args.out.exists() and not os.access(args.out,os.W_OK):
        raise ValueError("Output directory is not writable")
    identity={"config_sha256":engine.sha(CONFIG),"inputs":engine.sha(INPUTS),"mode":args.mode,
              "scope":PRODUCTION_LABEL if args.mode=="production" else "EXPLORATORY_"+args.mode.upper(),
              "engineering_release":cfg["engineering_release"],"formal_statistical_acceptance":False,
              "production_authorization":policy,
              "source":{p.name:engine.sha(p) for p in (*(Path(__file__).with_name(name) for name in ("release_common.py","main.py","marginal.py")),
                        ROOT/"multi_environment/run.py",ROOT/"locus_inference/scan.py",
                        ROOT/"parameter_selection/lfmm_diagnostics.py",ROOT/"spatial_inference/methods.py")}}
    return identity,host,workers


def lock_stage(out,identity):
    out.mkdir(parents=True,exist_ok=True)
    receipt=out/"identity.json"
    if receipt.is_file() and json.loads(receipt.read_text())!=identity:
        raise ValueError("Stage identity changed. Select a different output directory")
    engine.atomic_json(identity,receipt)
