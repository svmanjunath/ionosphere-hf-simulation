# ionosphere-hf-simulation

Idealised Chapman-layer simulation of the F2 layer and its effect on HF maximum usable frequency (MUF), with a first validation against Alpena (AL945) ionosonde foF2.

Code accompanying the manuscript "An Idealised Chapman-Layer Simulation of F2-Layer Variability and Its Effect on HF Maximum Usable Frequency" (Open Astronomy, manuscript astro-D-26-00035).

## Model in brief
- Chapman-alpha electron density profile, scale height H = 60 km.
- Peak density from a continuity equation with a 4 h time constant and an illustrative night-time source term (not fitted).
- foF2 = 8.98e-6 sqrt(Nm); Nm is interpolated linearly in F10.7 between two anchor values.
- Single-hop MUF on a spherical Earth with a secant law (paths up to 4000 km).
- Prescribed storm scenario: Nm x 0.55, with hm lowered by 20 km or raised by 30 km.

## Contents
| Folder | Content |
|---|---|
| `matlab/` | `ionosphere_hf_simulation_revised.m`: the model and figures 1-5. Run in MATLAB; its summary values match the Python version (foF2 12 LT 5.66 / 9.80 / 7.27 MHz, MUF depressions 22.7% and 30.0%). The manuscript figures were produced with the Python version. |
| `python/` | `model.py` (model and figures), `prep.py` (parses GIRO/DIDBase files), `val.py` (monthly validation), `summ.py` (summary and Figure 6) |
| `data/` | monthly observed F10.7 (NOAA SWPC), daily maximum Kp (GFZ), monthly validation results (quiet days, Kp <= 3) |
| `figures/` | manuscript figures |

## Data sources (not redistributed here)
- foF2 from Alpena (AL945, 45.07 N, 276.44 E): GIRO / DIDBase, https://giro.uml.edu (download your own copy).
- F10.7: NOAA Space Weather Prediction Center monthly observed indices.
- Kp: GFZ Helmholtz Centre for Geosciences (Matzka et al., 2021).

## Running
Python 3 with numpy, pandas and matplotlib.
1. Put the GIRO export files (`*data_for_validation.txt`) where `prep.py` expects them (edit the path at the top of the script), then run `python prep.py`.
2. `python val.py 50 -3` runs the validation (confidence score >= 50, quiet days defined by Kp <= 3).
3. `python summ.py` writes the summary and Figure 6.

MATLAB: run `matlab/ionosphere_hf_simulation_revised.m`. Place `validation_foF2.csv` next to it to enable the optional validation block.

## Known limitations
The model is idealised: no transport, winds, electric fields or winter anomaly. It is validated only at one mid-latitude site; see the paper for results and limits.

## Citation
See `CITATION.cff`. After the first release, Zenodo will issue a DOI: add it here.

## Licence
MIT (see `LICENSE`).
