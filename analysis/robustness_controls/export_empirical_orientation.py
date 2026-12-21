"""Export the accepted CIRR/Hybrid orientation control only (192 jobs)."""
import argparse
import hashlib
import json
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);a=ap.parse_args()
    r=a.root
    accepted=json.loads((r/'acceptance.json').read_text())
    assert accepted['stages']['empirical']['status']=='passed'
    rows=[json.loads(s) for s in (r/'results.jsonl').read_text().splitlines() if s.strip()]
    rows=[x for x in rows if x['stage']=='empirical' and x['method'] in ['ASEM','ASEM_Hybrid']]
    assert len(rows)==192 and all(x['status']=='completed' for x in rows)
    bykey={tuple(x[k] for k in ['method','reference','depth','replicate','orientation']):x for x in rows}
    pairs=[(x,bykey[tuple(x[k] for k in ['method','reference','depth','replicate'])+('original',)]) for x in rows if x['orientation']=='stored']
    assert len(pairs)==96
    assert all(x['theta_sha256']==y['theta_sha256'] for x,y in pairs)
    assert all(x['f1']==y['f1'] and x['identity_pct']==y['identity_pct'] for x,y in pairs)
    fields=['method','reference','target','depth','replicate','orientation','n_reads','read_bases','reads_sha256','status',
        'f1','identity_pct','precision','recall','c_theta','w_theta','u_t','theta_len','theta_sha256','source_manifest_sha256']
    wb=Workbook();readme=wb.active;readme.title='README'
    for line in [
        ['S7 Table','Empirical original-orientation control'],
        ['Design','192 completed jobs: 2 methods x 2 references x 8 depths x 3 replicates x 2 orientations'],
        ['Methods','ASEM=CIRR; ASEM_Hybrid=CIRR-Hybrid; frozen strand-aware snapshot dated 1 November 2026'],
        ['Source','Benchmark v1.5.0, followup/snapshot; source-manifest SHA256 in every row'],
        ['Input','Same primary mapped nonduplicate 150-bp human chrM BAM records as the main empirical experiment'],
        ['Stored','SAM/BAM SEQ as stored; reverse-strand mapped records already complemented'],
        ['Original','FLAG0x10 records reverse-complemented back to original sequencing orientation'],
        ['Pairing','Same selected record IDs and order in each orientation condition; same seed and depth rounding'],
        ['Truth','Independent phase-3 NA07000; rCRS primary mask 303-317, 16180-16195, 7230'],
        ['Metrics','Same neutral-ambiguity evaluator, fixed output orientation and primary mask for internal methods'],
        ['Result','All 96 stored/original pairs have identical output sequence SHA256 and metrics'],
        ['Scope','Orientation dependence within this preselected human pool; human-chrM selection bias remains'],
        ['Source manifest SHA256',hashlib.sha256((r/'frozen-followup/followup_snapshot.json').read_bytes()).hexdigest()],
        ['Runner SHA256',hashlib.sha256((r/'code/run_revision.py').read_bytes()).hexdigest()],
        ['Truth SHA256',hashlib.sha256((r/'NA07000_truth.fasta').read_bytes()).hexdigest()]]:
        readme.append(line)
    readme.column_dimensions['A'].width=28;readme.column_dimensions['B'].width=100
    for row in readme:
        row[1].alignment=Alignment(wrap_text=True,vertical='top')
        readme.row_dimensions[row[0].row].height=32
    sheet=wb.create_sheet('jobs');sheet.append(fields)
    for x in sorted(rows,key=lambda x:tuple(str(x[k]) for k in ['method','reference','depth','replicate','orientation'])):
        sheet.append([x[k] for k in fields])
    for ws in wb:
        ws.freeze_panes='A2';ws.auto_filter.ref=ws.dimensions
        for cell in ws[1]:cell.font=Font(bold=True,color='FFFFFF');cell.fill=PatternFill('solid',fgColor='264653')
    for col in sheet.columns:sheet.column_dimensions[col[0].column_letter].width=20
    out=r/'S7_Table.xlsx';wb.save(out)
    receipt={'rows':192,'matched_orientation_pairs':96,'identical_sequence_pairs':96,
        'workbook_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
        'source_manifest_sha256':hashlib.sha256((r/'frozen-followup/followup_snapshot.json').read_bytes()).hexdigest(),
        'runner_sha256':hashlib.sha256((r/'code/run_revision.py').read_bytes()).hexdigest(),
        'scope':'Selected human-chrM pool; orientation restored, selection unchanged.'}
    (r/'empirical-orientation-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt))

if __name__=='__main__':main()
