"""Paired imputation on identical held-out calls; aggregate-only public tables."""
import argparse
from collections import defaultdict

import numpy as np
import pandas as pd
import torch
from scipy.optimize import minimize_scalar
from scipy.special import softmax
from threadpoolctl import threadpool_limits

from src.common import CFG, CHECKPOINTS, MASK, MECHANISMS, NA, PRIVATE, REPORTS, RESULTS, load_panel, log, write_json
from src.data.sequence import Sequences
from src.models.encoder import Encoder
from src.training.train import configure, split_indices

TARGETS = {"strict": (CFG["accuracy_target"], CFG["nrc_target"]), "exploratory": (.90, .60)}


def load_model(mode, variant, device, trained=True):
    torch.manual_seed(CFG["seed"])
    model = Encoder(CFG, variant).to(device)
    if trained:
        ckpt = torch.load(CHECKPOINTS / f"{mode}_{variant}_best.pt", weights_only=True, map_location=device)
        if ckpt["config"] != CFG:
            raise ValueError("Checkpoint does not match current configuration")
        model.load_state_dict(ckpt["state"])
    return model.eval()


def donor_probabilities(x, donor, prior, bp):
    """Out-of-sample adaptation of repository dosage-distance matching."""
    result = np.broadcast_to(prior, x.shape + (3,)).copy()
    for start in range(0, len(bp), 32):
        end = min(start+32, len(bp))
        useful = abs(bp - np.median(bp[start:end])) <= 1_000_000
        if useful.sum() < 12:
            continue
        t, d = x[:, useful], donor[:, useful]
        tk, dk = (t < NA).astype("f"), (d < NA).astype("f")
        tv, dv = np.where(t < NA, t, 0).astype("f"), np.where(d < NA, d, 0).astype("f")
        overlap = tk @ dk.T
        distance = (tv**2 @ dk.T + tk @ (dv**2).T - 2 * (tv @ dv.T)).clip(0)
        distance = np.divide(distance, overlap, out=np.full_like(distance, np.inf),
                             where=overlap >= max(8, int(useful.sum())//3))
        k = min(len(donor), 64)
        idx = np.argpartition(distance, k-1, axis=1)[:, :k]
        nearest = np.take_along_axis(distance, idx, axis=1)
        for j in range(start, end):
            requested = np.flatnonzero(x[:, j] == MASK)
            if not len(requested):
                continue
            labels = donor[idx[requested], j]
            usable = (labels < NA) & np.isfinite(nearest[requested])
            dist = np.where(usable, nearest[requested], np.inf)
            valid = usable.sum(axis=1) >= 12
            floor = np.where(valid, dist.min(axis=1), 0)
            weight = np.where(usable, np.exp(-(dist - floor[:, None]) / .04), 0)
            posterior = np.stack([(weight*(labels == g)).sum(1) for g in range(3)], axis=1)
            posterior += .5*prior[j]
            result[requested[valid], j] = (posterior / posterior.sum(1, keepdims=True))[valid]
    return result


def shuffled_context(x, rng):
    shuffled = x.copy()
    for j in range(x.shape[1]):
        observed = shuffled[:, j] < NA
        shuffled[observed, j] = rng.permutation(shuffled[observed, j])
    return shuffled


def predict(panel, seq, samples, models, device, seed, num_mechanisms):
    rows, logits = [], defaultdict(list)
    rng = np.random.default_rng(seed)
    shuffle_rng = np.random.default_rng(seed + 4)
    with torch.inference_mode(), threadpool_limits(limits=2, user_api="blas"):
        for mech in num_mechanisms:
            for w, index in enumerate(seq.windows):
                ws = np.full(len(samples), w)
                x, truth, hold = seq.get(samples, ws, mech, rng)
                i, j = np.nonzero(hold)
                sites = index[j]
                rows.append(np.column_stack((samples[i], sites, np.full(len(sites), mech), truth[hold])))
                logits["B0"].append(np.log(seq.prior[sites]).astype("f"))
                n_site = int((index >= 0).sum())
                prob = donor_probabilities(x[:, :n_site], seq.g[seq.training, w, :n_site],
                                           seq.prior[index[:n_site]], panel["bp"][index[:n_site]])
                logits["B1"].append(np.log(prob[i,j].clip(1e-12)).astype("f"))
                for name, model in models.items():
                    data = shuffled_context(x, shuffle_rng) if name == "T_context_shuffled" else x
                    chunks = []
                    for block in range(0, len(samples), CFG["batch"]):
                        sl = slice(block, block+CFG["batch"])
                        xx, meta = seq.tensors(data[sl], ws[sl], device)
                        chunks.append(model(xx, meta)[0][hold[sl]].numpy())
                    logits[name].append(np.concatenate(chunks))
            log(f"Paired predictions on {len(samples)} birds, {MECHANISMS[mech]}")
    return np.concatenate(rows), {name: np.concatenate(parts) for name, parts in logits.items()}


def sums(row, prob):
    y, pred = row[:, 3], prob.argmax(1)
    correct = y == pred
    confidence = prob.max(1)
    eligible = (y != 0) | (pred != 0)
    pr = prob.astype(np.float64)
    dosage = pr[:, 1]+2*pr[:, 2]
    brier = (prob**2).sum(1) - 2*prob[np.arange(len(y)),y] + 1
    bin_id = np.minimum((confidence*10).astype(int), 9)
    base = np.column_stack(((3*y + pred)[:,None] == np.arange(9), dosage, dosage**2, y, y**2, dosage*y, brier))
    bins = bin_id[:, None] == np.arange(10)
    return np.column_stack((base, bins, bins*correct[:, None], bins*confidence[:, None])), correct, eligible, confidence


def metrics(stats):
    stats = np.atleast_2d(stats)
    cm = stats[:, :9].reshape(-1,3,3)
    n = cm.sum(axis=(1,2))
    p, g = cm.sum(1), cm.sum(2)
    diag = cm.diagonal(axis1=1, axis2=2)

    def ratio(a, b):
        a, b = np.broadcast_arrays(a, b)
        return np.divide(a, b, out=np.full(a.shape, np.nan), where=b>0)

    f1 = ratio(2*diag, p+g)
    macro = np.where(np.isfinite(f1),f1,0).sum(1)/np.maximum(1,np.isfinite(f1).sum(1))
    s_p, s_pp, s_y, s_yy, s_py, brier = stats[:, 9:15].T
    cov = n*s_py-s_p*s_y
    var_p = n*s_pp-s_p*s_p
    var_y = n*s_yy-s_y*s_y
    ece = ratio(abs(stats[:, 25:35]-stats[:, 35:45]).sum(1), n)
    return {"n": n, "accuracy": ratio(diag.sum(1),n), "nrc":ratio(diag[:,1:].sum(1), n-cm[:,0,0]),
            "macro_f1":macro, "nonref_exact_f1":ratio(2*diag[:,1:].sum(1), p[:,1:].sum(1)+g[:,1:].sum(1)),
            "dosage_r2_pooled":ratio(cov**2,np.maximum(0,var_p)*np.maximum(0,var_y)),
            "brier":ratio(brier,n), "ece":ece}


def metric_row(stats):
    return {key: float(value[0]) for key, value in metrics(stats).items()}


def reliability(stats, label):
    count, correct, confidence = stats[15:].reshape(3,10)
    return [{"model":label,"bin": i/10,"n": int(n), "accuracy": c/n, "mean_p": p/n}
            for i, (n,c,p) in enumerate(zip(count,correct,confidence,strict=True)) if n]


def curve(correct, eligible, confidence, label):
    output = []
    for threshold in np.unique(np.r_[np.linspace(0,1,201), confidence.min()]):
        use = confidence >= threshold
        n = int(use.sum())
        nr = int((use & eligible).sum())
        output.append({"model":label, "threshold":threshold, "accepted": n, "accepted_nonref_union":nr,
                       "coverage":n/len(use), "accuracy":float(correct[use].mean()) if n else np.nan,
                       "nrc":float(correct[use & eligible].mean()) if nr else np.nan})
    return pd.DataFrame(output)


def fit_temperature(logits, truth):
    def objective(t):
        p = softmax(logits / t, axis=1)
        return -np.log(p[np.arange(len(p)),truth].clip(1e-20)).mean()
    return float(minimize_scalar(objective, bounds=(.25,4.), method="bounded").x)


def stratifications(rows, panel, train, seq):
    i, site, mech, _ = rows.T
    genotype = seq.gt[train]
    n = (genotype != NA).sum(0)
    allele = np.where(genotype==NA,0,genotype).sum(0)/np.maximum(1,2*n)
    maf = np.minimum(allele,1-allele)
    return {"mechanism":np.asarray(MECHANISMS)[mech], "chromosome":panel["chrom"][site],
            "population":panel["population"][i], "sv_type":np.where(panel["kind"][site]==1,"INS","DEL"),
            "maf":pd.cut(maf[site], [-.001,.01,.05,.1,.2,.5], include_lowest=True).astype(str),
            "sv_length_bp":pd.cut(np.abs(panel["sv_length"][site]), [0,100,300,1000,np.inf]).astype(str),
            "missing_train":pd.cut(seq.site_missing[site], [-.001,.01,.05,.10,.25,1],include_lowest=True).astype(str)}


def bootstrap_counts(rows, panel, rng):
    groups = panel["component"][rows[:, 0]]
    _, index = np.unique(groups, return_inverse=True)
    units = len(np.unique(index))
    boot = rng.multinomial(units, np.full(units,1/units),size=CFG["bootstrap"])
    return index, boot


def aggregate_units(stats, index, units):
    totals = np.zeros((units, stats.shape[1]), dtype="d")
    np.add.at(totals, index, stats)
    return totals


def intervals(name, stats):
    output = []
    for key, values in stats.items():
        if key == "n" or not np.isfinite(values).any():
            continue
        low, high = np.nanquantile(values, [.025,.975])
        output.append(dict(model=name, metric=key, low=low, high=high))
    return output


def main(mode):
    device = configure()
    panel = load_panel()
    train, valid, test = split_indices(panel, mode)
    seq = Sequences(panel, train)
    variants = ["B2", "T1", "T_no_bp"] if mode == "main" else ["B2", "T1"]
    predictors = {v: load_model(mode,v,device) for v in variants}
    if mode == "main":
        predictors["T_context_shuffled"] = predictors["T1"]
    procedures = range(5) if mode == "main" else (1,3)
    val_rows, val_logits = predict(panel,seq,valid,predictors,device,CFG["seed"]+201,procedures)
    rows, test_logits = predict(panel,seq,test,predictors,device,CFG["seed"]+301,procedures)
    make_stats(mode, panel, seq, train, rows, test_logits, val_rows, val_logits)


def make_stats(mode, panel, seq, train, rows, test_logits, val_rows, val_logits):
    summaries, all_strata, cal, test_curves, val_curves, decisions, confusions, ci, by_locus = ([] for _ in range(9))
    boot_index, boot = bootstrap_counts(rows, panel, np.random.default_rng(CFG["seed"]+55))
    boot_metrics = {}
    strata = stratifications(rows,panel,train,seq)
    partitions = {(dim,str(value)): values == value for dim,values in strata.items() for value in np.unique(values)}
    results = {"sample":rows[:,0], "site":rows[:,1], "mechanism":rows[:,2], "truth":rows[:,3]}
    for label, prediction in test_logits.items():
        t = fit_temperature(val_logits[label],val_rows[:,3])
        pv, pt = softmax(val_logits[label]/t,axis=1), softmax(prediction/t,axis=1)
        results[label] = pt.astype("f")
        va, va_correct, va_nr, va_conf = sums(val_rows,pv)
        te, correct, eligible, conf = sums(rows,pt)
        summary = te.sum(0)
        raw = metric_row(sums(rows,softmax(prediction,axis=1))[0].sum(0))
        thresholds = curve(va_correct,va_nr,va_conf,label)
        val_curves.append(thresholds)
        test_curves.append(curve(correct,eligible,conf,label))
        cal.extend(reliability(summary,label))
        cal.extend(reliability(sums(rows,softmax(prediction,axis=1))[0].sum(0),label+"_raw"))
        ci0 = metrics(boot @ aggregate_units(te,boot_index,boot.shape[1]))
        boot_metrics[label] = ci0
        ci.extend(intervals(label,ci0))
        for name,(acc,nrc) in TARGETS.items():
            candidates = thresholds[(thresholds.accuracy>=acc) & (thresholds.nrc>=nrc) &
                                    (thresholds.accepted>=200) & (thresholds.accepted_nonref_union>=30)]
            chosen = candidates.iloc[0] if len(candidates) else None
            use = (conf>=chosen.threshold) if chosen is not None else np.zeros(len(conf),dtype=bool)
            accepted_statistics = te[use].sum(0)
            aggregate = aggregate_units(te*use[:,None],boot_index,boot.shape[1])
            accepted_repl = boot @ aggregate
            selected_metrics = metrics(accepted_repl)
            selected_metrics["coverage"] = selected_metrics["n"]/ci0["n"]
            ci.extend(intervals(label+"_"+name, selected_metrics))
            decisions.append({"model":label, "target":name, "accuracy_target":acc, "nrc_target":nrc,
                              "threshold":chosen.threshold if chosen is not None else np.nan,
                              "validation_coverage":chosen.coverage if chosen is not None else 0.,
                              "test_coverage":float(use.mean()), "test_n":int(use.sum()),
                              "test_accuracy":metric_row(accepted_statistics)["accuracy"] if use.any() else np.nan,
                              "test_nrc":metric_row(accepted_statistics)["nrc"] if use.any() else np.nan})
        for (dim, val), use in partitions.items():
            if use.sum() >= 100 and len(np.unique(rows[use,0])) >= 5:
                all_strata.append(dict(model=label, dimension=dim, level=val, **metric_row(te[use].sum(0))))
        for y in range(3):
            for p in range(3):
                confusions.append(dict(model=label, observed=y, predicted=p, n=int(summary[3*y+p])))
        # Locus-specific correlation removes between-locus frequency variation.
        loci, inv = np.unique(rows[:,1],return_inverse=True)
        sufficient = aggregate_units(te[:,:15],inv,len(loci))
        by_site = metric_dosage(sufficient)
        good = np.isfinite(by_site) & (sufficient[:,:9].sum(1)>=8)
        by_locus.extend(dict(model=label, site=int(locus), dosage_r2=value) for locus,value in zip(loci[good],by_site[good],strict=True))
        summaries.append(dict(model=label, temperature=t, raw_brier=raw["brier"], raw_ece=raw["ece"],
                              **metric_row(summary), dosage_r2_site_mean=np.mean(by_site[good]) if good.any() else np.nan,
                              dosage_r2_site_n=good.sum()))
    for label, other in boot_metrics.items():
        if label != "T1":
            ci.extend(intervals("T1_minus_"+label,{k: boot_metrics["T1"][k]-other[k] for k in other if k!="n"}))
    for key, frame in {"metrics":pd.DataFrame(summaries),"strata":pd.DataFrame(all_strata),"reliability":pd.DataFrame(cal),
                       "coverage_test":pd.concat(test_curves),"coverage_validation":pd.concat(val_curves),
                       "thresholds":pd.DataFrame(decisions),"confusion":pd.DataFrame(confusions),
                       "bootstrap":pd.DataFrame(ci),"dosage_by_site":pd.DataFrame(by_locus)}.items():
        frame.to_csv(RESULTS / f"{mode}_{key}.tsv", sep="\t", index=False)
    np.savez_compressed(PRIVATE / f"{mode}_predictions.npz", **results)
    log(f"{mode} imputation benchmark saved, {len(rows):,} identical test masks and {len(val_rows):,} validation masks")


def metric_dosage(stats):
    n = stats[:,:9].sum(1)
    a, aa, b, bb, ab = stats[:,9:14].T
    var_p, var_y = n*aa-a*a, n*bb-b*b
    # A constant posterior dosage has undefined within-locus correlation.
    reliable = (var_p > 1e-10*np.maximum(1,n*aa)) & (var_y > 0)
    return np.divide((n*ab-a*b)**2,var_p*var_y,out=np.full(len(n),np.nan),where=reliable)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["main","fold0"])
    main(parser.parse_args().mode)
