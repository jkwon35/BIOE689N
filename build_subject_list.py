"""
Build the candidate subject list for the NKI-RS CPCA / sliding-window project.

What it does (no data download needed, only file names):
  1. Reads age/sex from NKI_BIDS/study-NKI_desc-participants.tsv
  2. For each subject x session, checks whether all three standard rest runs
     (acq-645, acq-1400, acq-CAP) exist in NKI_XCP-D for the 4S256 atlas
  3. Keeps one session per subject (earliest session with all three runs)
  4. Assigns age groups and prints counts by age group x sex
  5. Saves candidates.csv

Run from ~/nki_project:
    python build_subject_list.py
"""

from pathlib import Path
import pandas as pd

ROOT = Path.home() / "nki_project"
BIDS = ROOT / "NKI_BIDS"
XCPD = ROOT / "NKI_XCP-D"

ATLAS = "4S256Parcels"
RUNS = {"645": "acq-645", "1400": "acq-1400", "2500": "acq-CAP"}  # TR (ms) -> acq label


def ts_path(sub, ses, acq):
    """Path to a parcel time series file (may be a not-yet-downloaded annex link)."""
    name = (f"{sub}_{ses}_task-rest_{acq}_space-fsLR_seg-{ATLAS}"
            f"_stat-mean_timeseries.tsv")
    return XCPD / sub / ses / "func" / name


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


# 1. demographics
demo = pd.read_csv(BIDS / "study-NKI_desc-participants.tsv", sep="\t")
demo = demo[["participant_id", "session_id", "sex", "age"]].dropna(subset=["age", "sex"])
demo["sub"] = "sub-" + demo["participant_id"].astype(str)
demo["ses"] = "ses-" + demo["session_id"].astype(str)

# 2. check which sessions have all three standard rest runs
def has_all_runs(row):
    # is_symlink() works for annexed files that are not downloaded yet
    return all(ts_path(row["sub"], row["ses"], acq).is_symlink()
               or ts_path(row["sub"], row["ses"], acq).exists()
               for acq in RUNS.values())

demo["all_rest_runs"] = demo.apply(has_all_runs, axis=1)
cand = demo[demo["all_rest_runs"]].copy()

# 3. one session per subject: earliest session (lowest age) with all runs
cand = cand.sort_values(["sub", "age"]).drop_duplicates("sub", keep="first")

# 4. age groups
cand["age_group"] = cand["age"].apply(age_group)
cand = cand.dropna(subset=["age_group"])

order = ["child", "adolescent", "early_adult", "adult_ref"]
counts = (cand.groupby(["age_group", "sex"]).size()
          .unstack(fill_value=0).reindex(order))
print("Subjects with all three standard rest runs (one session each):\n")
print(counts)
print(f"\nTotal: {len(cand)}  (youth 6-21: {(cand['age'] < 22).sum()})")

# 5. save
out = cand[["sub", "ses", "participant_id", "session_id", "age", "sex", "age_group"]]
out.to_csv(ROOT / "candidates.csv", index=False)
print(f"\nSaved {ROOT / 'candidates.csv'}")
