from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "artifacts" / "test_evaluation" / "exact_sequence_test_metrics.csv"
OUTDIR = ROOT / "figures" / "data" / "derived"

OUTDIR.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(INPUT)
df["split"] = "test"

# Wide table
wide_path = OUTDIR / "exact_sequence_test_metrics_for_R.csv"
df.to_csv(wide_path, index=False)

# Long table for ggplot2
metric_cols = ["mae", "rmse", "r2", "spearman", "error_factor", "twofold_dilutions"]
id_cols = [c for c in df.columns if c not in metric_cols]

long_df = df.melt(
    id_vars=id_cols,
    value_vars=metric_cols,
    var_name="metric",
    value_name="value",
)

long_path = OUTDIR / "exact_sequence_test_metrics_long_for_R.csv"
long_df.to_csv(long_path, index=False)

print(f"Wrote: {wide_path}")
print(f"Wrote: {long_path}")
