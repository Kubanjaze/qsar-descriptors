import sys
if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import argparse, os, warnings
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from sklearn.linear_model import Ridge, Lasso, ElasticNet
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import LeaveOneOut
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score, mean_absolute_error
RDLogger.DisableLog("rdApp.*")

FAMILY_COLORS = {"benz": "#4C72B0", "naph": "#DD8452", "ind": "#55A868",
                 "quin": "#C44E52", "pyr": "#8172B2", "bzim": "#937860", "other": "#808080"}

DESCRIPTOR_NAMES = [
    "MW", "LogP", "TPSA", "HBD", "HBA", "RotBonds",
    "AromaticRings", "RingCount", "FractionCSP3", "HeavyAtomCount", "MolMR", "BertzCT",
]


def compute_descriptors(mol):
    return [
        Descriptors.MolWt(mol),
        Descriptors.MolLogP(mol),
        Descriptors.TPSA(mol),
        rdMolDescriptors.CalcNumHBD(mol),
        rdMolDescriptors.CalcNumHBA(mol),
        rdMolDescriptors.CalcNumRotatableBonds(mol),
        rdMolDescriptors.CalcNumAromaticRings(mol),
        rdMolDescriptors.CalcNumRings(mol),
        rdMolDescriptors.CalcFractionCSP3(mol),
        mol.GetNumHeavyAtoms(),
        Descriptors.MolMR(mol),
        Descriptors.BertzCT(mol),
    ]


def load_compounds(path):
    df = pd.read_csv(path)
    records, n_bad = [], 0
    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(str(row["smiles"]))
        if mol is None:
            n_bad += 1
            continue
        try:
            pic50 = float(row["pic50"])
        except (KeyError, ValueError):
            continue
        if np.isnan(pic50):
            continue
        fam = str(row["compound_name"]).split("_")[0]
        descs = compute_descriptors(mol)
        records.append({
            "compound_name": str(row["compound_name"]),
            "family": fam if fam in FAMILY_COLORS else "other",
            "pic50": pic50,
            **{name: val for name, val in zip(DESCRIPTOR_NAMES, descs)},
        })
    print(f"  {len(records)} valid ({n_bad} skipped)")
    return pd.DataFrame(records)


def loo_cv(X, y, model):
    loo = LeaveOneOut()
    y_pred = np.zeros(len(y))
    for train_idx, test_idx in loo.split(X):
        m = type(model)(**model.get_params())
        m.fit(X[train_idx], y[train_idx])
        y_pred[test_idx] = m.predict(X[test_idx])
    return y_pred


def main():
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="output")
    args = parser.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    print(f"\nLoading: {args.input}")
    df = load_compounds(args.input)
    X_raw = df[DESCRIPTOR_NAMES].values.astype(float)
    y = df["pic50"].values

    # Scale for linear models
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X_raw)

    models = {
        "Ridge": Ridge(alpha=1.0),
        "Lasso": Lasso(alpha=0.01, max_iter=10000),
        "ElasticNet": ElasticNet(alpha=0.01, l1_ratio=0.5, max_iter=10000),
        "RandomForest": RandomForestRegressor(n_estimators=200, random_state=42, n_jobs=-1),
    }

    results = []
    preds = {}
    print("\nLOO-CV per model:")
    for name, model in models.items():
        X_in = X_raw if name == "RandomForest" else X_scaled
        y_pred = loo_cv(X_in, y, model)
        r2 = r2_score(y, y_pred)
        mae = mean_absolute_error(y, y_pred)
        preds[name] = y_pred
        results.append({"model": name, "loo_r2": round(r2, 4), "loo_mae": round(mae, 4)})
        print(f"  {name:15s}  R²={r2:.3f}  MAE={mae:.3f}")

    res_df = pd.DataFrame(results).sort_values("loo_r2", ascending=False)
    res_df.to_csv(os.path.join(args.output_dir, "qsar_results.csv"), index=False)
    print(f"Saved: {args.output_dir}/qsar_results.csv")

    # Ridge coefficients (on scaled data → interpretable)
    ridge_full = Ridge(alpha=1.0).fit(X_scaled, y)
    coef_df = pd.DataFrame({"descriptor": DESCRIPTOR_NAMES, "coefficient": ridge_full.coef_})
    coef_df = coef_df.reindex(coef_df["coefficient"].abs().sort_values(ascending=False).index)
    coef_df.to_csv(os.path.join(args.output_dir, "ridge_coefficients.csv"), index=False)

    # Best model for scatter
    best_model = res_df.iloc[0]["model"]
    y_best = preds[best_model]
    best_r2 = res_df.iloc[0]["loo_r2"]
    best_mae = res_df.iloc[0]["loo_mae"]

    # Plot
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    # Scatter: actual vs predicted (best model)
    for fam, color in FAMILY_COLORS.items():
        mask = df["family"] == fam
        if mask.sum() == 0:
            continue
        ax1.scatter(y[mask], y_best[mask], c=color, label=fam, s=60, alpha=0.85, edgecolors="white", lw=0.5)
    lo, hi = min(y.min(), y_best.min()) - 0.2, max(y.max(), y_best.max()) + 0.2
    ax1.plot([lo, hi], [lo, hi], "k--", lw=1, label="Perfect")
    ax1.set_xlabel("Actual pIC50", fontsize=11)
    ax1.set_ylabel("Predicted pIC50 (LOO-CV)", fontsize=11)
    ax1.set_title(f"{best_model} (R²={best_r2:.3f}, MAE={best_mae:.3f})", fontsize=11, fontweight="bold")
    ax1.legend(fontsize=8, loc="upper left")
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

    # Bar chart: Ridge coefficients
    colors_bar = ["#e41a1c" if c > 0 else "#377eb8" for c in coef_df["coefficient"]]
    ax2.barh(coef_df["descriptor"], coef_df["coefficient"], color=colors_bar, edgecolor="white")
    ax2.axvline(0, color="black", lw=0.8)
    ax2.set_xlabel("Ridge Coefficient (scaled)", fontsize=11)
    ax2.set_title("Ridge Descriptor Importance", fontsize=11, fontweight="bold")
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)

    plt.suptitle("QSAR with Interpretable 2D Descriptors", fontsize=13, fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(args.output_dir, "qsar_plot.png"), dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved: {args.output_dir}/qsar_plot.png")

    print(f"\n--- QSAR Results (LOO-CV, 12 descriptors) ---")
    print(res_df.to_string(index=False))
    print(f"\n--- Top 5 Ridge Descriptors ---")
    print(coef_df.head(5).to_string(index=False))
    print("\nNote: ECFP4 RF baseline (Phase 37): R²=0.729, MAE=0.268")
    print("\nDone.")


if __name__ == "__main__":
    main()
