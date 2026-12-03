# Fig. 3A formal genome-wide Circos

Formal associations are pending. The release contains the GRCg7b BCF contig-length table and the rendering interface. Genomic tests from the Chr1 pilot remain in Fig. 3B–I.

```bash
python figures/fig3/scripts/formal_circos.py /path/to/approved_formal_artifact --out /path/to/new/fig3A
```

The input manifest must specify `panel_id`, `scope=formal_genome_wide`, `kind=observed`, `assembly=GRCg7b`, `coordinate_system=vcf_1_based_inclusive`, `bcf_sha256`, `alpha`, `production_config_sha256`, `model_configuration`, `p_definition`, `q_family`, `robust_candidate_rule`, and SHA-256 entries for both compressed TSVs below. The renderer compares the identity of every ALT, graph record, chromosome, anchor, endpoint and index with the digest derived from the frozen BCF. Statistical scope and candidate selection rules are reviewed before release.

| File | Required TSV columns |
|---|---|
| `markers.tsv.gz` | locus, chrom, position, end, record_id, alt_index, sv_type (insertion/deletion/complex/other) |
| `associations.tsv.gz` | locus, environment (bio3/bio15/bio18/wind/srad), p, q, status (tested/untested), robust_candidate (true/false) |

There must be one row for every frozen ALT–environment combination. Untested rows have blank probabilities and false candidate flags. The ALT inventory must be drawn from the verified frozen BCF. P and q use the supplied definitions. The submitted candidate rule is reviewed separately during statistical approval. Associations and density use 1-based VCF anchors. Chromosomes and unplaced contigs follow the BCF inventory.

The release decision in `deployment/acceptance.json` must accept the model and bind its configuration hash. The selectively imputed panel uses the original BCF coordinate and record-identity digest and its own genotype checksum. Validation artifacts cannot activate the formal renderer.

For the expanded model, declare the complete ordered environment family in both the analysis manifest and the accepted deployment decision. The renderer checks the full ALT × environment table before drawing. Use `--tracks bio1 bio15 wind vapr elev` or another selection of up to five members per Circos page. Track selection does not change the test family or its supplied adjusted probabilities.
