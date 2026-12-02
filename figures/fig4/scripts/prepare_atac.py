"""Intersect reviewed GRCg7b deletion spans with six published ATAC peak sets."""
import argparse
from datetime import date
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import tarfile

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from figures.shared.contract import FIGURES

BASE = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255760'
PAPER = 'https://doi.org/10.1038/s41467-024-53692-6'
PUBLIC = 'https://www.ncbi.nlm.nih.gov/geo/info/geo_policies.html'
SIZES = {'GSE255760_RAW.tar': 5693440, 'GSE255760_series_matrix.txt.gz': 2338}
RECEIPT = FIGURES / 'fig4/data/v2/atac_receipt.json'
CONTEXT_BP = 20_000


def prepare(source, out, accessed):
    inputs = {}
    for name, size in SIZES.items():
        file = source / name
        if file.stat().st_size != size:
            raise ValueError(f'GEO source byte count differs: {name}')
        inputs[name] = {'bytes': size, 'sha256': hashlib.sha256(file.read_bytes()).hexdigest(),
                        'url': f'{BASE}/{"suppl" if name.endswith(".tar") else "matrix"}/{name}'}
    if RECEIPT.exists():
        expected = json.loads(RECEIPT.read_text())
        if expected['inputs'] != inputs:
            raise ValueError('Deposited files differ from the audited release.')
    meta = {}
    mtx = source / 'GSE255760_series_matrix.txt.gz'
    with gzip.open(mtx, 'rt') as stream:
        for row in csv.reader(stream, delimiter='\t'):
            if row and row[0] in ('!Sample_title', '!Sample_geo_accession', '!Sample_source_name_ch1',
                                  '!Sample_supplementary_file_1'):
                meta[row[0]] = row[1:]
            if row and row[0] == '!Sample_data_processing' and all('Assembly: GRCg7b' in r for r in row[1:]):
                meta['assembly'] = row[1:]
    if len(meta.get('assembly', [])) != 6:
        raise ValueError('Six assembly-confirmed GEO sample metadata rows are required.')
    accessions = meta['!Sample_geo_accession']
    samples = dict(zip(accessions, zip(meta['!Sample_title'], meta['!Sample_source_name_ch1'],
                                      meta['!Sample_supplementary_file_1'])))
    targets = pd.read_csv(FIGURES / 'fig4/data/candidate_registry.tsv', sep='\t').drop_duplicates('locus')
    if not (targets.assembly.eq('GRCg7b') & targets.chrom.astype(str).eq('1')
            & targets.refseq_match & targets.variant_type.eq('deletion')).all():
        raise ValueError('Reviewed GRCg7b chromosome 1 deletion spans required.')
    length = pd.read_csv(FIGURES / 'fig3/data/v2/grcg7b_contigs.tsv', sep='\t', dtype={'chrom': str})
    lengths = length.set_index('chrom').length
    rows, sources, summary = [], [], []
    with tarfile.open(source / 'GSE255760_RAW.tar') as archive:
        members = {member.name.split('_')[0]: member for member in archive.getmembers() if member.isfile()}
        if set(members) != set(accessions):
            raise ValueError('GEO archive members do not match the GEO metadata sample IDs.')
        for accession in accessions:
            item = members[accession]
            title, tissue, url = samples[accession]
            if item.name != url.rsplit('/', 1)[-1]:
                raise ValueError('Unexpected GEO archive member name.')
            blob = archive.extractfile(item).read()
            peaks = pd.read_csv(gzip.open(io.BytesIO(blob), 'rt'), sep='\t', header=None)
            if peaks.shape[1] != 10 or len(peaks) == 0:
                raise ValueError(f'Invalid narrowPeak file: {accession}')
            peaks.columns = ['chrom', 'start', 'end', 'peak', 'score', 'strand', 'signal', 'logp', 'logq', 'summit']
            peaks['chrom'] = peaks.chrom.astype(str).str.removeprefix('chr')
            peaks = peaks[peaks.chrom.eq('1')]
            if peaks.empty or not ((peaks.start >= 0) & (peaks.start < peaks.end) & (peaks.end <= lengths['1'])).all():
                raise ValueError(f'Invalid or absent GRCg7b Chr1 peak intervals: {accession}')
            sources.append([accession, title, tissue, 'ATAC-seq', 'GRCg7b', '0-based half-open', len(blob),
                            hashlib.sha256(blob).hexdigest(), url.replace('ftp:', 'https:', 1), accessed,
                            'Public GEO record; separate data license unspecified in series matrix', PUBLIC, PAPER])
            for candidate in targets.itertuples():
                start, end = int(candidate.deleted_start)-1, int(candidate.deleted_end)
                near = peaks[peaks.end.gt(max(0, start-CONTEXT_BP)) & peaks.start.lt(end+CONTEXT_BP)]
                direct = 0
                for peak in near.itertuples():
                    overlap = max(0, min(peak.end, end)-max(peak.start, start))
                    direct += overlap > 0
                    rows.append([candidate.locus, accession, title, peak.chrom, peak.start, peak.end, peak.peak,
                                 peak.signal, overlap, start, end])
                summary.append([candidate.locus, accession, title, tissue, len(near), direct])
    out.mkdir(exist_ok=True, parents=True)
    tables = {
        'atac_nearby_peaks': (rows, ['locus', 'accession', 'sample', 'chrom', 'peak_start0', 'peak_end0',
                                    'peak', 'signal', 'deleted_overlap_bp', 'deletion_start0', 'deletion_end0']),
        'atac_overlap_summary': (summary, ['locus', 'accession', 'sample', 'tissue', 'peaks_within_20kb',
                                           'peaks_overlapping_deletion']),
        'atac_sources': (sources, ['accession', 'sample', 'tissue', 'assay', 'assembly', 'coordinates',
                                   'bytes', 'sha256', 'url', 'accessed', 'licensing', 'policy', 'citation']),
    }
    for key, (data, fields) in tables.items():
        pd.DataFrame(data, columns=fields).to_csv(out / f'{key}.tsv', sep='\t', index=False)
    (out / 'atac_receipt.json').write_text(json.dumps({'status': 'PASS', 'series': 'GSE255760', 'inputs': inputs,
        'nearby_context_bp': CONTEXT_BP, 'assay': 'ATAC-seq', 'samples': list(samples),
        'coordinates': 'Converted 1-based closed deleted bases to 0-based half-open; no lift-over',
        'context': 'Six deposited peak sets of abdominal fat from FL/LL. Counts are descriptive and tissue-specific.',
        'derived_sha256': {k: hashlib.sha256((out / f'{k}.tsv').read_bytes()).hexdigest() for k in tables}},
        indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--out', type=Path, default=FIGURES / 'fig4/data/v2')
    parser.add_argument('--accessed', type=date.fromisoformat, default=date(2026, 12, 2))
    args = parser.parse_args()
    prepare(args.source, args.out, args.accessed.isoformat())
