import random
import runpy
import time

import pandas as pd


WORKFLOW = runpy.run_path(
    "src/data/09_homology_split/"
    "02_compute_pairwise_identity.py"
)

make_aligner = WORKFLOW["make_aligner"]
compute_pair_metrics = WORKFLOW["compute_pair_metrics"]

MASTER_INPUT = (
    "artifacts/homology_split/v1/"
    "master_population.csv"
)

N_PAIRS = 10000
SEED = 42


def main():

    df = pd.read_csv(MASTER_INPUT)

    sequences = df["sequence"].tolist()

    rng = random.Random(SEED)

    aligner = make_aligner()

    start = time.perf_counter()

    for _ in range(N_PAIRS):

        i, j = sorted(
            rng.sample(range(len(sequences)), 2)
        )

        metrics = compute_pair_metrics(
            sequences[i],
            sequences[j],
            aligner,
        )

        assert (
            metrics["identical_positions"]
            <= metrics["aligned_non_gap_positions"]
        )

    elapsed = time.perf_counter() - start

    rate = N_PAIRS / elapsed

    print("ALIGNMENT_MATRIX: BLOSUM62")
    print("BENCHMARK_PAIRS:", N_PAIRS)
    print("SECONDS:", round(elapsed, 3))
    print("ALIGNMENTS_PER_SECOND:", round(rate, 3))

    print(
        "ESTIMATED_CPU_MINUTES:",
        round(40333671 / rate / 60, 2)
    )

    print(
        "ESTIMATED_CHUNK_SECONDS:",
        round(200000 / rate, 2)
    )

    print("BENCHMARK: PASS")


if __name__ == "__main__":
    main()
