"""
Step 2 of NKI-RS data prep: QC filtering + pilot download + time-series export.

Run from ~/nki_project (with `conda activate nki`):
    python prepare_data.py --pilot 2      # 2 subjects per age-group x sex (16 total)
    python prepare_data.py --all          # everyone with all 3 rest runs (paper-like)
    python prepare_data.py --all --strict # + drop XCP-D motion_exclude (robustness)

Outputs (in ~/nki_project/data/):
    subjects.csv                         one row per subject (one session each)
    timeseries/<sub>_<ses>_TR<645|1400|2500>.npy    (timepoints x 200 cortical parcels)
    parcel_labels.txt                    the 200 Schaefer parcel names, in column order

Notes
- Uses only the three standard rest runs (acq-645, acq-1400, acq-CAP); VARIANT/RR runs excluded.
- A session is kept only if all three runs exist and none is flagged by XCP-D motion_exclude.
- One session per subject: the earliest (youngest age) session that passes.
- Time series are saved as delivered by XCP-D (36P incl. GSR, 0.01-0.08 Hz). NOT z-scored.
"""

import argparse
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path.home() / "nki_project"
BIDS = ROOT / "NKI_BIDS"
XCPD = ROOT / "NKI_XCP-D"
OUT = ROOT / "data"
TS_DIR = OUT / "timeseries"

ATLAS = "4S256Parcels"
RUNS = {"645": "645", "1400": "1400", "2500": "CAP"}  # TR(ms) -> acq label
GROUPS = ["child", "adolescent", "early_adult", "adult_ref"]


def age_group(age):
    if 6 <= age < 13:
        return "child"
    if 13 <= age < 18:
        return "adolescent"
    if 18 <= age < 22:
        return "early_adult"
    if 22 <= age <= 64:
        return "adult_ref"
    return None


def run_prefix(sub, ses, acq):
    return f"sub-{sub}_ses-{ses}_task-rest_acq-{acq}"


def ts_file(sub, ses, acq):
    return (XCPD / f"sub-{sub}" / f"ses-{ses}" / "func" /
            f"{run_prefix(sub, ses, acq)}_space-fsLR_seg-{ATLAS}_stat-mean_timeseries.tsv")


def motion_file(sub, ses, acq):
    return (XCPD / f"sub-{sub}" / f"ses-{ses}" / "func" /
            f"{run_prefix(sub, ses, acq)}_motion.tsv")


# ---------------------------------------------------------------- 1. subject table
def build_subject_table(use_xcpd_exclude=False):
    demo = pd.read_csv(BIDS / "study-NKI_desc-participants.tsv", sep="\t")
    demo = demo[["participant_id", "session_id", "sex", "age"]].dropna(subset=["age", "sex"])
    demo = demo.rename(columns={"participant_id": "sub", "session_id": "ses"})
    demo["sub"] = demo["sub"].astype(str)
    demo["ses"] = demo["ses"].astype(str)

    qc_path = XCPD / "study-NKI_desc-func_qc.tsv"
    if not qc_path.exists() or qc_path.stat().st_size == 0:
        subprocess.run(["datalad", "get", "-d", str(XCPD), str(qc_path)], check=True)
    qc = pd.read_csv(qc_path, sep="\t", dtype={"sub": str, "ses": str, "acq": str})
    qc = qc[(qc["task"] == "rest") & (qc["acq"].isin(RUNS.values()))]

    # one row per sub/ses with per-run mean FD and exclusion flag
    wide = qc.pivot_table(index=["sub", "ses"], columns="acq",
                          values=["mean_fd", "motion_exclude", "num_retained_volumes"],
                          aggfunc="first")
    wide.columns = [f"{v}_{a}" for v, a in wide.columns]
    wide = wide.reset_index()

    acqs = list(RUNS.values())
    has_all = wide[[f"mean_fd_{a}" for a in acqs]].notna().all(axis=1)
    excl = wide[[f"motion_exclude_{a}" for a in acqs]].astype(str).apply(lambda s: s.str.lower())
    not_excluded = excl.isin(["0", "0.0", "false"]).all(axis=1)  # handles 0/1 or True/False
    wide["xcpd_pass"] = not_excluded
    keep = has_all & not_excluded if use_xcpd_exclude else has_all
    wide = wide[keep].copy()

    # rename to TR labels for readability
    for tr, a in RUNS.items():
        wide = wide.rename(columns={f"mean_fd_{a}": f"meanFD_TR{tr}",
                                    f"num_retained_volumes_{a}": f"nvol_TR{tr}"})
    wide["meanFD_avg"] = wide[[f"meanFD_TR{tr}" for tr in RUNS]].mean(axis=1)
    wide = wide.drop(columns=[c for c in wide.columns if c.startswith("motion_exclude")])

    df = demo.merge(wide, on=["sub", "ses"], how="inner")
    df["age_group"] = df["age"].apply(age_group)
    df = df.dropna(subset=["age_group"])
    df = df.sort_values(["sub", "age"]).drop_duplicates("sub", keep="first")
    df["low_motion"] = df["meanFD_avg"] < 0.2
    return df.reset_index(drop=True)


# ---------------------------------------------------------------- 2. download
def download(rows):
    paths = []
    for _, r in rows.iterrows():
        for acq in RUNS.values():
            paths += [str(ts_file(r["sub"], r["ses"], acq)),
                      str(motion_file(r["sub"], r["ses"], acq))]
    for i in range(0, len(paths), 200):  # chunk to keep the command line short
        subprocess.run(["datalad", "get", "-d", str(XCPD), *paths[i:i + 200]], check=True)


# ---------------------------------------------------------------- 3. export
def cortical_columns(columns):
    """4S256 = Schaefer 200 cortical (cols 0-199, LH_/RH_ names) + 56 subcortical/cerebellar."""
    cort = list(columns[:200])
    assert all(re.match(r"^(LH|RH)_", c) for c in cort), "first 200 columns are not all Schaefer"
    assert not re.match(r"^(LH|RH)_", columns[200]), "column 201 still looks cortical"
    return cort


def export(rows):
    TS_DIR.mkdir(parents=True, exist_ok=True)
    labels, notes = None, []
    for _, r in rows.iterrows():
        for tr, acq in RUNS.items():
            ts = pd.read_csv(ts_file(r["sub"], r["ses"], acq), sep="\t")
            if labels is None:
                labels = cortical_columns(ts.columns)
                (OUT / "parcel_labels.txt").write_text("\n".join(labels))
            x = ts[labels].to_numpy(dtype=float)
            n_nan = int(np.isnan(x).any(axis=0).sum())
            n_zero = int((np.nan_to_num(x) == 0).all(axis=0).sum())
            if n_nan or n_zero:
                notes.append(f"{r['sub']} TR{tr}: {n_nan} NaN parcels, {n_zero} all-zero parcels")
            np.save(TS_DIR / f"sub-{r['sub']}_ses-{r['ses']}_TR{tr}.npy", x)
    return notes


# ---------------------------------------------------------------- main
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--pilot", type=int, help="subjects per age-group x sex")
    g.add_argument("--all", action="store_true")
    ap.add_argument("--strict", action="store_true",
                    help="also drop sessions flagged by XCP-D motion_exclude")
    args = ap.parse_args()

    OUT.mkdir(exist_ok=True)
    df = build_subject_table(use_xcpd_exclude=args.strict)
    print(f"Included (all 3 rest runs{', XCP-D motion_exclude applied' if args.strict else ''}), "
          "one session each:\n")
    print(df.groupby(["age_group", "sex"]).size().unstack(fill_value=0).reindex(GROUPS))
    print("\nMean FD by group x sex:\n")
    print(df.groupby(["age_group", "sex"])["meanFD_avg"].mean().unstack().reindex(GROUPS).round(3))
    print("\nLow-motion subset (mean FD < 0.2 mm):\n")
    print(df[df["low_motion"]].groupby(["age_group", "sex"]).size().unstack(fill_value=0).reindex(GROUPS))

    if args.pilot:
        sel = (df.groupby(["age_group", "sex"], group_keys=False)
                 .apply(lambda d: d.sample(min(len(d), args.pilot), random_state=0)))
    else:
        sel = df
    sel = sel.reset_index(drop=True)

    print(f"\nDownloading {len(sel)} subjects x 3 runs ...")
    download(sel)
    notes = export(sel)

    sel.to_csv(OUT / "subjects.csv", index=False)
    print(f"\nSaved {len(sel)} subjects to {OUT}")
    if notes:
        print("\nParcels with NaN / all-zero values:")
        print("\n".join(notes))
    else:
        print("No NaN or all-zero parcels found.")
