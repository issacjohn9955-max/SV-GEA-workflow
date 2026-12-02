"""Build the auditable candidate registry and optionally archive validated extended models."""
import argparse
from pathlib import Path

import pandas as pd

from annotations import DATA, trim
from common import ASSEMBLY, HERE, PRIMARY, Pilot, digest, load_json, read, require, verify_file, write


def pick(frame, rows):
    return frame.merge(pd.DataFrame(rows, columns=["locus", "environment"]),
                       on=["locus", "environment"], validate="many_to_one")


def extended(data, folder):
    evidence = load_json(folder / "fingerprint.json")
    require(load_json(folder / "progress.json")["status"] == "complete" and
            all(data.receipts.get(k) == v for k, v in evidence["parent"].items()),
            "Extended run has different parent checkpoints or is incomplete")
    sections = {"Joint K=3": "lfmm_pc3_k3_joint", "Joint K=10": "lfmm_pc3_k10_joint"}
    sections.update({f"Single {env.upper()} K=5": f"lfmm_pc3_k5_{env}" for _, env in data.candidates})
    frames, sources = [], []
    for name, stage in sections.items():
        path = folder / stage
        for filename, record in load_json(path / "checkpoint.json").items():
            verify_file(path / filename, record)
        sources.append((stage, digest(path / "checkpoint.json")))
        tab = read(path / "associations.tsv.gz")
        frames.append(pick(tab, data.candidates).assign(model=name))
    main = pick(data.lfmm.query("pc_count == 3"), data.candidates).assign(model="Joint K=5")
    out = pd.concat([main, *frames], ignore_index=True)
    write(out, HERE / "shared" / "extended_lfmm.tsv")
    validate = pd.DataFrame(sources, columns=["checkpoint", "sha256"])
    validate.loc[len(validate)] = ["extended_fingerprint", digest(folder / "fingerprint.json")]
    write(validate, HERE / "shared" / "extended_sources.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", type=Path)
    args = parser.parse_args()
    data = Pilot()
    reference = read(DATA / "reference_checks.tsv").set_index("locus")
    repeats = read(DATA / "repeatmasker.tsv")
    gene_table = read(DATA / "refseq106.tsv").query("type == 'gene'")
    regulation_path = DATA / "ensembl_regulation_2026-08.tsv"
    regulation = read(regulation_path) if regulation_path.is_file() else None
    registry = []
    for rank, (locus, env) in enumerate(data.candidates, start=1):
        m = data.markers.loc[locus]
        gt = data.gt(locus)
        groups = data.groups_for(locus)
        lfmm = data.model(data.lfmm, locus, env)
        partial = data.model(data.partial, locus, env)
        kind, start, end, deleted, inserted = trim(m.ref, m.alt, m.position)
        genes = gene_table[gene_table.start.le(end) & gene_table.end.ge(start)]
        overlap = repeats[repeats.start.le(end) & repeats.end.ge(start)]
        regulation_types = {}
        if regulation is not None:
            features = regulation[regulation.start.le(end) & regulation.end.ge(start)]
            regulation_types = {"ensembl_regulatory_annotations": len(features),
                                "ensembl_regulatory_types": ";".join(sorted(features.type.unique()))}
        same_sign = lfmm.beta.gt(0).all() or lfmm.beta.lt(0).all()
        registry.append(dict(
            order=rank, locus=locus, environment=env, cohort="pilot_chr1_10mb_1505",
            choice="prespecified detailed example" if (locus, env) == PRIMARY else "all three LFMM2 models BH q<=0.05",
            evidence_grade="pilot LFMM2 association candidate; PC sensitivity support",
            assembly=ASSEMBLY, chrom=m.chrom, vcf_pos=m.position, vcf_end=m.end, record_id=m.record_id,
            alt_index=m.alt_index, ref_length=len(m.ref), alt=m.alt, variant_type=kind, deleted_start=start,
            deleted_end=end, deleted_bp=deleted, inserted_bp=inserted,
            refseq_match=reference.loc[locus, "refseq_match"],
            called=gt.ploidy.gt(0).sum(), diploid=gt.ploidy.eq(2).sum(),
            alt_frequency=gt.target.sum()/gt.ploidy.sum(), usable_groups=groups.af_target.notna().sum(),
            lfmm_pc="3,5,10", latent_k="5", solver=data.run.settings["lfmm_solver"],
            covariates="joint climate+PCs+lon+lat+latent factors", same_beta_sign=same_sign,
            partial_q_min=partial.q.min(), rda_global_gate="failed_all_pc",
            refseq_gene_overlaps=";".join(genes.name.unique()),
            repeatmasker_families=";".join(overlap.name.unique()),
            **regulation_types,
            **{f"lfmm_pc{row.pc_count}_{col}": getattr(row, col)
               for row in lfmm.itertuples() for col in ("beta", "p_gc", "q")},
            **{f"partial_pc{row.pc_count}_{col}": getattr(row, col)
               for row in partial.itertuples() for col in ("rho", "p", "q")}
        ))
    write(pd.DataFrame(registry), HERE / "shared" / "candidate_registry.tsv")
    write(data.rda, HERE / "shared" / "rda_global.tsv")
    write(data.axes, HERE / "shared" / "rda_axes.tsv")
    if args.extended:
        extended(data, args.extended)


if __name__ == "__main__":
    main()
