# Phase 50 — QSAR with Interpretable Descriptors

**Version:** 1.1 | **Tier:** Standard | **Date:** 2026-03-26

## Goal
Build a QSAR model using human-readable 2D molecular descriptors instead of Morgan fingerprints.
Compare against the Phase 37 RF fingerprint model (LOO-CV R²=0.729, MAE=0.268).

CLI: `python main.py --input data/compounds.csv`

Outputs: qsar_results.csv, ridge_coefficients.csv, qsar_plot.png

## Logic
- Compute 12 RDKit 2D descriptors: MW, LogP, TPSA, HBD, HBA, RotBonds, AromaticRings,
  RingCount, FractionCSP3, HeavyAtomCount, MolMR, BertzCT
- Models: Ridge, Lasso, ElasticNet (on StandardScaler-scaled X), RandomForest (raw X)
- All with LOO-CV; Ridge coefficients saved for interpretability

## Results

| Model | LOO-CV R² | LOO-CV MAE |
|---|---|---|
| Ridge | **0.812** | 0.266 |
| ElasticNet | 0.810 | 0.266 |
| Lasso | 0.788 | 0.276 |
| RandomForest | 0.570 | 0.391 |
| **ECFP4 RF baseline (Phase 37)** | **0.729** | **0.268** |

### Top Ridge Descriptors (scaled coefficients)

| Descriptor | Coefficient | Direction |
|---|---|---|
| HBA | -0.486 | More H-bond acceptors → lower pIC50 |
| TPSA | +0.466 | Higher polar surface area → higher pIC50 |
| LogP | +0.390 | More lipophilic → higher pIC50 |
| MolMR | -0.297 | Larger molar refractivity → lower pIC50 |
| RotBonds | -0.289 | More flexible → lower pIC50 |

## Key Concepts
- RDKit 2D molecular descriptors (12 properties: MW, LogP, TPSA, HBD, HBA, etc.)
- Ridge, Lasso, ElasticNet regression with StandardScaler preprocessing
- LOO-CV for model comparison on small dataset (n=45)
- Interpretable coefficients from Ridge for SAR insight

## Verification Checklist
- [x] Ridge R² = 0.812 (beats ECFP4 RF baseline of 0.729)
- [x] Top descriptors: HBA (negative), TPSA (positive), LogP (positive)
- [x] qsar_results.csv, ridge_coefficients.csv, qsar_plot.png saved to output/
- [x] 4 models compared: Ridge, Lasso, ElasticNet, RF

## Risks
- 12 descriptors with 45 samples is still a relatively high descriptor-to-sample ratio for linear models
- Scaled coefficients assume linear relationships; non-linear descriptor-activity relationships may be missed

## Key Insights
- Ridge with 12 descriptors (R²=0.812) **outperforms** ECFP4 RF with 2048 bits (R²=0.729)
- Interpretable model beats the complex fingerprint model on this 45-compound dataset
- RF on descriptors underperforms (R²=0.570): non-linear tree model suffers more from n=45
- Linear models + descriptors = best combination for small, drug-like datasets
- SAR story: high TPSA + LogP compounds are more potent — consistent with lipophilic binding pocket hypothesis

## Deviations from Plan
- None; plan implemented as specified.
