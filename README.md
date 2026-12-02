# Sex × age differences in recurrent brain propagations (NKI-RS)

BIOE689N final project

Replicates and extends Byeon et al. 2026 (*Nat Commun* 17:1012) on NKI-RS:
CPCA propagation patterns from childhood to adulthood, tested for sex × age-group
differences, and compared with sliding-window dynamic FC.

### Dataset & preprocessing
- **Source:** NKI-Rockland Sample, Reproducible Brain Charts (RBC) release — fMRIPrep 24.1.1 + XCP-D
- **Denoising:** 36P (6 motion params + global signal + WM + CSF, with derivatives and quadratic terms), despiking, 0.01–0.08 Hz Butterworth bandpass; no volume censoring
- **Parcellation:** 4S256 → first 200 columns only (Schaefer 200 cortical parcels, 7-network labels); 56 subcortical/cerebellar parcels dropped
- https://drive.google.com/file/d/124LoD7GNUrzeE5zSsUwggei6Bc_vOgsC/view?usp=sharing `nki_share.zip` 

### Inclusion steps
1. **Demographics available:** age and sex recorded in the RBC participants file
2. **Age 6–64 years**, binned as in Byeon et al. (2026):
   - child: 6 ≤ age < 13
   - adolescent: 13 ≤ age < 18
   - early adult: 18 ≤ age < 22
   - adult reference: 22–64
3. **All three standard resting-state runs in the same session:**
   - `acq-645`: TR = 0.645 s, ~900 volumes
   - `acq-1400`: TR = 1.4 s, 404 volumes
   - `acq-CAP`: TR = 2.5 s, 120 volumes
   - VARIANT / RR runs excluded
4. **One session per subject:** earliest qualifying session (mostly BAS1) → **N = 876** (youth 331, adults 545)
5. **Full cortical coverage:** excluded subjects with any parcel set to NaN by XCP-D (coverage < 50%) in any run → 12 removed, **N = 864**
6. **Head motion:** mean framewise displacement (FD), averaged across the three runs, < 0.4 mm → 92 removed, **final N = 772** (youth 267, adults 505)

### Final sample
| Age group | Female | Male | Mean FD, F / M (mm) |
|---|---|---|---|
| Child (6–12) | 46 | 66 | 0.210 / 0.236 |
| Adolescent (13–17) | 41 | 57 | 0.170 / 0.175 |
| Early adult (18–21) | 30 | 27 | 0.163 / 0.137 |
| Adult reference (22–64) | 344 | 161 | 0.188 / 0.182 |
| **Total** | **461** | **311** | |

### Rationale
- **FD < 0.4 mm:** Byeon et al. do not report a motion threshold for NKI. This cutoff reproduces their youth sample size (267 vs. 269; adults 505 vs. 487). At 0.3 mm youth N = 230; at 0.5 mm youth N = 281.
- **XCP-D `motion_exclude` flag not applied:** it would reduce N to 367 (youth 196, adults 171), far below the paper's sample.
- **All three runs required:** allows testing whether patterns replicate across TRs within the same subjects, as in the paper.
