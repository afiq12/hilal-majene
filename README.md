# hilal-majene

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24025239.svg)](https://doi.org/10.5281/zenodo.24025239)

An open pipeline for the physical visibility of the lunar crescent with reanalysis-driven extinction.
Code and data accompanying:

> Agung, A., Arsyad, A. A., Marwan, Putriani, S. *Physical visibility of the lunar crescent with reanalysis-driven
> extinction: testing the MABIMS criterion at Majene, Indonesia.* Under review.

The pipeline couples a JPL ephemeris (Skyfield) to a Schaefer-type twilight-sky and crescent-contrast model, restated in SI
photometric units and closed with the contrast-threshold model of Crumey (2014, MNRAS 442, 2600). The visual extinction
coefficient is computed evening by evening from NASA POWER reanalysis meteorology (MERRA-2 humidity and temperature,
CERES SYN1deg aerosol optical depth; CERES cloud amount is used only as a separate screening variable). The absolute zero point of
the model (target area of a thin crescent, field factor, twilight-sky level) is not predicted; it is fixed by one explicit,
reported empirical offset anchored to the Yallop zone B/C boundary for an assumed reference extinction.

## What is new in version 1.1.0 (revision after peer review)

- `run_majene.py` stores, for every evening, the curve of the index against extinction (`*_Vk.csv`), the per-evening
  extinction gradient, and the index under alternative assumptions (target area, aerosol-dependent sky).
- `calibrate.py` now derives the offset by running all evenings at the uniform reference extinction and solves the
  critical extinction directly on each evening's curve (no sample-wide slope).
- `revision_analysis.py` produces the bootstrap intervals, sensitivity tests and most numbers quoted in the paper
  (`results/revision_numbers.txt`).
- `contrast.py`: switches `SUM_MODE`, `SKY_K_GAMMA`, `SKY_SCAT_FACTOR` for the sensitivity tests; defaults reproduce v1.0.1.
- Each evening is flagged by the provenance of its atmospheric inputs (`met_source`: `csv` = all date-specific,
  `csv+clim` = partly climatological, `climatology` = monthly means).
- The Majene extract `data/power_majene_daily.csv` is now the same download as `data/grid/power_majene.csv`.
- `cloud_hourly.py` screens each Majene evening with the hourly CERES cloud amount at the twilight hours
  (`data/power_majene_hourly_cloud.csv`) and compares it with the daily mean (`results/cloud_hourly_numbers.txt`).
- Map drawn on a coastline base map; a seventh regression test was added.

## Contents

| Path | Content |
| --- | --- |
| `ephemeris.py` | Site definition, conjunctions, sunset and moonset, crescent geometry (altitudes, elongation, ARCV, DAZ, width W', lag), Yallop best time |
| `atmosphere.py` | NASA POWER / ERA5 CSV reader; V-band extinction (Rayleigh, aerosol from AOD or humidity, ozone, water vapour); Rozenberg air mass |
| `contrast.py` | Twilight sky (Sultan 2007 anchor, Schaefer 1998 alternative), crescent luminance (Krisciunas & Schaefer 1991), Crumey (2014) threshold, physical visibility index; MABIMS, Yallop q, Odeh V |
| `run_majene.py` | Full pipeline for one site, 2000 to 2030 |
| `run_grid.py` | Same pipeline for the eight West Sulawesi points in `data/grid/` |
| `calibrate.py` | Empirical zero-point offset for three reference extinctions, direct critical extinction, classification tables |
| `revision_analysis.py` | Bootstrap intervals, sensitivity tests, numbers quoted in the paper |
| `make_figures*.py`, `make_map_sulbar.py` | Data figures of the paper (`LANG_FIG=en` for English labels); the map needs `basemap` |
| `data/` | NASA POWER daily extracts (Majene and eight grid points), seven public rukyat reports of Kanwil Kemenag Sulawesi Barat (2023 to 2026) |
| `results/` | Per-evening tables (384 evenings) for Majene and the grid points, calibrated table, grid summary |
| `figures/` | Figures as used in the paper |
| `tests/test_checks.py` | Seven regression tests against the published reference values used in the paper |

Code comments are partly in Indonesian; all function names, outputs and this documentation are in English.

## Installation and use

```bash
pip install -r requirements.txt
python run_majene.py --start 2000 --end 2030 --met data/power_majene_daily.csv      # about 90 s
python calibrate.py output/hilal_majene_2000_2030.csv
python run_grid.py                                                                    # about 12 min
# sensitivity analysis (needs both sky models):
python run_majene.py --met data/power_majene_daily.csv --tag run_sultan07
python run_majene.py --met data/power_majene_daily.csv --sky-model schaefer98 --tag run_schaefer98
python revision_analysis.py
python cloud_hourly.py
LANG_FIG=en python make_figures.py && LANG_FIG=en python make_figures_calib.py && LANG_FIG=en python make_map_sulbar.py
```

On Windows (Command Prompt), run `set LANG_FIG=en` once and then the three figure scripts without the `LANG_FIG=en` prefix.

Options of `run_majene.py`: `--threshold crumey|schaefer` (default crumey), `--sky-model sultan07|schaefer98` (default sultan07),
`--sky-scale`, `--field-factor`, `--sb-factor`, `--lat --lon --elev` for another site.
The ephemeris defaults to DE421 shipped with `skyfield-data`; place `de440s.bsp` in `data/` to use DE440s.

## Tests

```bash
python tests/test_checks.py        # or: python -m pytest tests/
```

The seven tests pin the implementation to the reference numbers used for verification in the paper:
T1 extra-atmospheric crescent luminance against Sultan (2007, Table I), within 12 per cent;
T2 Crumey (2014) threshold for a 0.16 arcmin target on 0.86 cd/m2 (38, against Sultan's Blackwell reading of 37);
T3 twilight luminance of the Sultan anchor at solar altitude -5 deg (about 1.5 cd/m2);
T4 Yallop q zone boundaries;
T5 Rayleigh, ozone and water-vapour extinction terms of Schaefer (1993) at sea level;
T6 date and hour of the first conjunction of 2026 against the almanac;
T7 direct solution of the critical extinction on a synthetic curve, and the ratio of the two limiting target areas.

Versions used for the paper: Python 3.13, NumPy 2.5.3, pandas 3.0.5, SciPy 1.18.1, Matplotlib 3.11.2, Skyfield 1.55,
skyfield-data. All results in the paper were produced with DE421.

## Data sources and licences

NASA POWER data are provided by the NASA Langley Research Center POWER Project funded through the NASA Earth Science
Directorate Applied Science Program (https://power.larc.nasa.gov). Rukyat reports are transcribed from the public news
pages of Kanwil Kementerian Agama Sulawesi Barat (URLs in the CSV). Code is released under the MIT licence (`LICENSE`).

## How to cite

Please cite the paper and the archived version of this repository (see `CITATION.cff` and the Zenodo DOI badge).
