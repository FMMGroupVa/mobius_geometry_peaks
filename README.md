# A common Möbius geometry for peaked signals: the structure of dipolar propagation

Support and reproducibility materials for the article by Cristina Rueda and Christian Canedo (University of Valladolid).

## Contents

- `Rscripts/`: empirical figures, peak-profile comparisons, San Nicolas gravity profiles and refitting of the industrial and voltammetry examples.
- `PythonScripts/`: numerical checks of the supplementary results on dipolar and damped transient profiles.
- `datos/`: observations, saved fits, parameters and selection tables used in the article. The data sources are described in the article and its supplementary material.

## Reproduction

Run from the repository root. R scripts use base R, except `San_Nicolas.R`, which requires `R.matlab`.

```sh
Rscript Rscripts/Mobius_figuras_main_supp.R
Rscript Rscripts/Comparacion_perfiles_FMM_final.R
Rscript Rscripts/San_Nicolas.R
Rscript Rscripts/Mobius_refinar_ejemplos.R
python -m pip install -r requirements.txt
python PythonScripts/Dipolar_and_transient_profiles.py
```

All R outputs are saved under `results/`. The empirical figure script uses the saved fits without re-estimation. The refinement script reads only the two observation files (`Industrial_observations.csv` and `Voltammetry_observations.csv`), uses a fixed random seed and writes new fits separately. Because the historical initial fits are not used, new optimization results may differ from the saved fits. The original acquisition and preprocessing of the remaining empirical series are not reproduced here.

In the observation files, `x` is the recorded coordinate, `observed` the signal value and `angle` the normalized angular coordinate. The selection manifest records the angular mapping for each saved fit. `Comparison.csv` records the historical refinement results.
