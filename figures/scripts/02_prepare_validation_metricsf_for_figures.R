from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "artifacts" / "test_evaluation" / "exact_sequence_test_metrics.csv"
OUTDIR = ROOT / "figures" / "data" / "derived"

OUTDIR.mkdir(parents=True, exist_ok=True)