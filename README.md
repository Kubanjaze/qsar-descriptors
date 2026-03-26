# qsar-descriptors — Phase 50

QSAR model using 12 human-readable 2D descriptors (MW, LogP, TPSA, HBD/HBA, etc.) vs Morgan fingerprints. Ridge regression LOO-CV R²=0.812 — outperforms Phase 37 ECFP4 RF baseline (R²=0.729).

## Usage

```bash
PYTHONUTF8=1 python main.py --input data/compounds.csv
```

## Outputs

- `output/qsar_results.csv` — LOO-CV R² and MAE per model
- `output/ridge_coefficients.csv` — Ridge descriptor coefficients (scaled)
- `output/qsar_plot.png` — actual vs predicted scatter + Ridge coefficient bar chart
