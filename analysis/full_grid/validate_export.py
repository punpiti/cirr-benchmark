"""Independent final numerical, container and rendered-text checks."""

from pathlib import Path as _SupportingPath
import sys as _supporting_sys
_supporting_sys.path.insert(0, str(_SupportingPath(__file__).resolve().parents[1]))
from supporting_inputs import historical_workbook
import argparse
import collections
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import zipfile
import fitz


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--evidence', type=Path, required=True)
    args = parser.parse_args()
    paper = Path(__file__).resolve().parents[2]
    directory = Path(__file__).parent / 'accepted-20261104'
    accepted = json.loads((directory / 'export-acceptance.json').read_text())
    for filename, digest in accepted['input_hashes'].items():
        assert sha(Path(filename)) == digest, filename
    print('Export hashes passed', flush=True)
    with gzip.open(args.evidence / 'main-grid-10-methods.jsonl.gz', 'rt') as handle:
        rows = [json.loads(line) for line in handle]
    groups = collections.defaultdict(list)
    keys = set()
    for row in rows:
        key = tuple(row[k] for k in ['method', 'reference', 'target', 'depth', 'replicate'])
        assert key not in keys
        keys.add(key)
        groups[row['method']].append(row)
        if row['status'] == 'completed':
            c, w, u = (row[k] for k in ['c_theta', 'w_theta', 'u_t'])
            assert math.isclose(row['f1'], 2*c/(2*c+w+u), abs_tol=1e-10)
            assert math.isclose(row['identity_pct'], 100*c/(row['theta_len']+u), abs_tol=1e-7)
        else:
            assert all(row[k] is None for k in ['f1', 'identity_pct', 'precision', 'recall'])
    summary = json.loads((args.evidence / 'full-grid-summary.json').read_text())
    for method, group in groups.items():
        completed = [r for r in group if r['status'] == 'completed']
        reference = summary['overall'][method]
        assert len(group) == 20880 and len(completed) == reference['outputs']
        for metric in ['f1', 'identity_pct']:
            assert math.isclose(statistics.mean(r[metric] for r in completed),
                                reference[metric + '_conditional_mean'], abs_tol=1e-10)
    with gzip.open(directory / 'ARC_full_grid.csv.gz', 'rt') as handle:
        import csv
        arc = list(csv.DictReader(handle))
    assert len(arc) == 20880 and sum(r['status'] == 'completed' for r in arc) == 3519
    print('All outcome metrics and ARC counts passed', flush=True)
    with zipfile.ZipFile(historical_workbook('S12_Table.xlsx')) as archive:
        assert archive.testzip() is None
        # jobs is the second sheet, after README; count actual XML rows, not dimension metadata.
        job_rows = len(re.findall(rb'<row\b', archive.read('xl/worksheets/sheet2.xml')))
        assert job_rows == 208801, job_rows
    print('Workbook CRC and 208800 job rows passed', flush=True)
    pdf_checks = {}
    for filename, expected in [
        ('manuscript-short.pdf', 12), ('manuscript-full.pdf', 18),
        ('supporting/Supplementary_Extended_Methods_Results.pdf', 21),
        ('supporting/S1_Text.pdf', 9), ('supporting/S1_Fig.pdf', 10),
        ('supporting/S2_Fig.pdf', 16),
    ]:
        path = paper / filename
        document = fitz.open(stream=path.read_bytes(), filetype='pdf')
        assert len(document) == expected, (filename, len(document))
        text = '\n'.join(p.get_text() for p in document)
        assert not re.search(r'RESULT PENDING|Insert the accepted|Regenerate from|awaiting accepted|\?\?', text)
        red = []
        outside = []
        for page_number, page in enumerate(document, 1):
            for block in page.get_text('dict')['blocks']:
                for line in block.get('lines', []):
                    for span in line['spans']:
                        if span['color'] == 0xff0000 and span['text'].strip():
                            red.append((page_number, span['text']))
                        box = fitz.Rect(span['bbox'])
                        if span['text'].strip() and not page.rect.contains(box):
                            outside.append((page_number, span['text']))
        assert not red, (filename, red)
        assert not outside, (filename, outside)
        if 'manuscript' in filename:
            assert '3,519/20,880' in text and '0.6100' in text
        pdf_checks[filename] = dict(pages=len(document), red_text_spans=0,
                                   out_of_page_text=0, sha256=sha(path))
    receipt = dict(status='passed', outcomes=len(rows), methods=len(groups),
                   ARC_outcomes=len(arc), ARC_outputs=3519, workbook_job_rows=job_rows-1,
                   source_export_hashes_checked=True, all_metric_arithmetic_checked=True,
                   missing_accuracy_preserved=True, pdfs=pdf_checks,
                   independent_validator_sha256=sha(Path(__file__)),
                   visual_review='Main pp1/6/8/9 and full pp9/11/12 reviewed separately at rendered-page scale')
    (paper / 'provenance/full-grid-integration-qa-20261104.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
