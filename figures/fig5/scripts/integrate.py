"""Connect the registered pilot candidates to Fig. 4 and audited feature eligibility."""
import argparse
from pathlib import Path

from analyze import FIGURES, PILOT_RESULTS, read, write

KEYS = ['locus', 'environment']


def integrate(data, out):
    source = FIGURES / 'fig4'
    registry = read(source / 'data/candidate_registry.tsv')
    selected = read(data / 'stability.tsv')
    markers = read(PILOT_RESULTS / 'prepared/marker_catalog.tsv.gz')
    matching = registry.merge(markers[['locus', 'position', 'end', 'record_id', 'alt_index', 'alt']], on='locus',
                              suffixes=('_registry', '_panel'), validate='many_to_one')
    if not (matching.vcf_pos.eq(matching.position) & matching.vcf_end.eq(matching.end)
            & matching.alt_index_registry.eq(matching.alt_index_panel)
            & matching.record_id_registry.eq(matching.record_id_panel)
            & matching.alt_registry.eq(matching.alt_panel)).all():
        raise ValueError('Candidate GRCg7b ALT identity differs from the prediction feature catalog.')
    integrated = registry[KEYS + ['assembly', 'chrom', 'vcf_pos', 'vcf_end', 'record_id', 'alt_index',
        'lfmm_pc3_q', 'lfmm_pc5_q', 'lfmm_pc10_q', 'partial_pc3_q', 'rda_global_gate', 'refseq_gene_overlaps',
        'repeatmasker_families', 'ensembl_regulatory_annotations']].merge(selected, on='locus', validate='many_to_one')
    support = read(source / 'data/v2/ld_pair_support.tsv').query('population == "all"')
    frequencies = read(source / 'data/v2/pooled_frequency_block_bootstrap.tsv').query('cohort == "full"')
    peaks = read(source / 'data/v2/atac_overlap_summary.tsv').groupby('locus', as_index=False).agg(
        atac_peak_sets=('sample', 'size'), direct_atac_overlap=('peaks_overlapping_deletion', 'sum'))
    integrated = integrated.merge(support[KEYS + ['max_focal_r2', 'max_focal_r2_pair_n']], on=KEYS,
                                  validate='one_to_one').merge(
        frequencies[KEYS + ['n_groups', 'n_called', 'alt_frequency', 'lo', 'hi']], on=KEYS, validate='one_to_one')
    integrated = integrated.merge(peaks, on='locus', validate='many_to_one')
    if len(integrated) != len(registry) or integrated.duplicated(KEYS).any():
        raise ValueError('Candidate integration did not preserve the registered ALT–environment combinations.')
    integrated['out_of_fold_feature_contribution'] = 'not_identified'
    integrated['reason'] = 'Kernel ridge evaluates the joint ALT representation; correlated features and small test blocks limit attribution'
    out.mkdir(exist_ok=True, parents=True)
    write(integrated, out / 'integrative_evidence.tsv')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=FIGURES / 'fig5/data')
    parser.add_argument('--out', type=Path, default=FIGURES / 'fig5/derived')
    args = parser.parse_args()
    integrate(args.data, args.out)
