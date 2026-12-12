#!/usr/bin/env python3
"""
main.py
Selecciona subjects con antecedentes de fibrilación auricular (AF) y obtiene sus
ECG en ritmo sinusal. Produce:
 - af_subjects.txt
 - matched_studies.csv
 - copia de los .hea/.dat en out_dir/files/...  (o un .tar.gz si --archive)
"""
import argparse
import os
import sys
import shutil
import pandas as pd
import tarfile

def read_csv(path):
    return pd.read_csv(path, dtype=str, low_memory=False)

def infer_record_map(record_list_path):
    if not os.path.exists(record_list_path):
        return {}
    rl = read_csv(record_list_path)
    # Try common column names
    for col in ('path','file_path','record_path','filename','record'):
        if col in rl.columns and 'study_id' in rl.columns:
            return {str(r['study_id']): r[col] for _, r in rl.iterrows() if pd.notna(r.get('study_id'))}
    # fallback: if there's a column that looks like a full file path, try to find it
    path_cols = [c for c in rl.columns if 'path' in c or 'file' in c or 'record' in c]
    if 'study_id' in rl.columns and path_cols:
        col = path_cols[0]
        return {str(r['study_id']): r[col] for _, r in rl.iterrows() if pd.notna(r.get('study_id'))}
    return {}

def build_wfdb_paths(files_root, subject, study):
    group = subject[:5]
    base = os.path.join(files_root, group, subject, f"s{study}", study)
    return base + '.hea', base + '.dat'

def contains_any(text, terms):
    if not isinstance(text, str):
        return False
    t = text.lower()
    return any(term in t for term in terms)

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--mm', required=True, help='machine_measurements.csv')
    p.add_argument('--record_list', default='record_list.csv', help='record_list.csv (optional)')
    p.add_argument('--files_root', default='files', help='root dir for WFDB files')
    p.add_argument('--out', default='af_results', help='output directory')
    p.add_argument('--archive', action='store_true', help='create tar.gz archive instead of copying files')
    p.add_argument('--af_terms', nargs='*', default=['atrial fibrillation','atrial fib'], help='terms indicating AF')
    p.add_argument('--sinus_terms', nargs='*', default=['sinus','sinus rhythm','sinus rhytm'], help='terms indicating sinus rhythm')
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    out_files_dir = os.path.join(args.out, 'files')
    if not args.archive:
        os.makedirs(out_files_dir, exist_ok=True)

    print("Reading", args.mm)
    mm = read_csv(args.mm)
    report_cols = [c for c in mm.columns if c.startswith('report_')]
    if 'subject_id' not in mm.columns or 'study_id' not in mm.columns:
        print("CSV lacks required 'subject_id' or 'study_id' columns.", file=sys.stderr)
        sys.exit(1)

    # Identify subjects with AF
    af_mask = mm[report_cols].fillna('').apply(lambda col: col.str.contains('|'.join(args.af_terms), case=False, regex=True))
    af_rows = mm[af_mask.any(axis=1)]
    af_subjects = sorted(af_rows['subject_id'].dropna().unique().tolist())
    with open(os.path.join(args.out, 'af_subjects.txt'), 'w') as f:
        for s in af_subjects:
            f.write(f"{s}\n")
    print(f"Found {len(af_subjects)} unique subjects with AF (written to af_subjects.txt)")

    # Prepare record_list mapping
    record_map = infer_record_map(args.record_list) if os.path.exists(args.record_list) else {}
    if record_map:
        print("Using record_list mapping for study -> path resolution (more reliable).")
    else:
        print("No usable record_list mapping found; will construct paths from subject/study and files_root.")

    # For AF subjects, find studies whose reports mention sinus terms
    mm_af = mm[mm['subject_id'].isin(af_subjects)].copy()
    sinus_mask = mm_af[report_cols].fillna('').apply(lambda col: col.str.contains('|'.join(args.sinus_terms), case=False, regex=True))
    sinus_rows = mm_af[sinus_mask.any(axis=1)].copy()
    matched = []
    for _, row in sinus_rows.iterrows():
        subject = str(row['subject_id'])
        study = str(row['study_id'])
        # use record_map if available
        if study in record_map:
            rec = str(record_map[study])
            # if rec is a directory or path without extension, try to derive hea/dat
            if rec.endswith('.hea'):
                hea = rec
                dat = rec[:-4] + '.dat'
            elif rec.endswith('.dat'):
                dat = rec
                hea = rec[:-4] + '.hea'
            else:
                # assume rec is a path without filenames
                hea = os.path.join(rec, f"{study}.hea")
                dat = os.path.join(rec, f"{study}.dat")
        else:
            hea, dat = build_wfdb_paths(args.files_root, subject, study)
        found = os.path.exists(hea) and os.path.exists(dat)
        matched_report = ';'.join([str(row[c]) for c in report_cols if pd.notna(row.get(c,'')) and contains_any(str(row.get(c,'')), args.sinus_terms)][:4])
        matched.append({'subject_id': subject, 'study_id': study, 'matched_report': matched_report, 'hea': hea, 'dat': dat, 'found': found})

    matched_df = pd.DataFrame(matched)
    matched_df.to_csv(os.path.join(args.out, 'matched_studies.csv'), index=False)
    print(f"Matched rows with sinus mentions: {len(matched_df)} (details in matched_studies.csv)")

    # collect files: either copy into out/files/... preserving subfolders, or archive
    added = 0
    if args.archive:
        archive_path = os.path.join(args.out, 'af_sinus_ecgs.tar.gz')
        with tarfile.open(archive_path, "w:gz") as tar:
            for _, m in matched_df.iterrows():
                if m['found']:
                    for fpath in (m['hea'], m['dat']):
                        if os.path.exists(fpath):
                            tar.add(fpath, arcname=os.path.relpath(fpath))
                            added += 1
        print(f"Archive created: {archive_path} ({added} files added)")
    else:
        for _, m in matched_df.iterrows():
            if m['found']:
                rel_dest_dir = os.path.join(out_files_dir, os.path.dirname(os.path.relpath(m['hea'], start=args.files_root)))
                os.makedirs(rel_dest_dir, exist_ok=True)
                for fpath in (m['hea'], m['dat']):
                    if os.path.exists(fpath):
                        dest = os.path.join(rel_dest_dir, os.path.basename(fpath))
                        shutil.copy2(fpath, dest)
                        added += 1
        print(f"Copied {added} files into {out_files_dir} (ready for WinSCP download)")

    print("Done. Revisa:", os.path.join(args.out))

if __name__ == '__main__':
    main()
    