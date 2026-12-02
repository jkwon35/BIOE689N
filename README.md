# Sex × age differences in recurrent brain propagations (NKI-RS)

BIOE689N final project
Replicates and extends Byeon et al. 2026 (*Nat Commun* 17:1012) on NKI-RS:
CPCA propagation patterns from childhood to adulthood, tested for sex × age-group
differences, and compared with sliding-window dynamic FC.

## Data
- Source: Reproducible Brain Charts (RBC) NKI, fMRIPrep 24.1.1 + XCP-D
  (36P + GSR, 0.01–0.08 Hz), Schaefer 200 cortical parcels (from 4S256).
- Shared separately as `nki_share.zip` 

## Final sample (N = 772)
| age group | F | M |
|---|---|---|
| child (6–12) | 46 | 66 |
| adolescent (13–17) | 41 | 57 |
| early adult (18–21) | 30 | 27 |
| adult reference (22–64) | 344 | 161 |

Inclusion: all 3 rest runs (TR 645 / 1400 / 2500 ms), one session per subject,
no parcels with < 50% coverage, mean FD < 0.4 mm. Use rows with `include == True`.


## Reproduce the data
```bash
conda activate nki                      # python 3.11, datalad, pandas, numpy
datalad clone https://github.com/ReproBrainChart/NKI_BIDS.git
datalad clone https://github.com/ReproBrainChart/NKI_XCP-D.git
python preprocessing/prepare_data.py --all
```
Time series are **not z-scored**; z-score each parcel over time before analysis.
Use `meanFD_avg` as a covariate and rerun on `low_motion == True` as a robustness check.
