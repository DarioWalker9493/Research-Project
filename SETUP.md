# Research Project Setup

Computational environment for the antimicrobial peptide prediction and design project.

## Cluster

Project directory:
    /data/users/dwalker/Research-Project

Conda environment:
    /data/users/dwalker/conda-envs/research-project

Activate:
    conda activate /data/users/dwalker/conda-envs/research-project

## Python and uv

Python:
    3.11.9

Project requirement:
    >=3.11.9,<3.12

Dependencies are managed with uv.

Synchronize environment:
    uv sync

Run Python:
    uv run python <script>

## Core dependencies

- pandas
- requests
- scikit-learn
- scipy
- joblib
- xgboost
- torch
- transformers

Exact versions are stored in pyproject.toml and uv.lock.

## GPU environment

GPU partition:
    pgpu

Tested GPU:
    NVIDIA GeForce RTX 2080 Ti

Available VRAM:
    approximately 10.75 GB

PyTorch:
    2.6.0+cu124

CUDA runtime:
    12.4

Start an interactive GPU session:
    srun -p pgpu --gres=gpu:1 --time=00:10:00 --pty bash

Test GPU:
    uv run python -c "import torch; print(torch.__version__); print(torch.cuda.is_available()); print(torch.cuda.get_device_name(0))"

No legacy cluster PyTorch or CUDA module is required.

## Hugging Face

Model cache:
    /data/users/dwalker/hf-cache

Set before using Hugging Face models:
    export HF_HOME=/data/users/dwalker/hf-cache

## ESM-2

Successfully tested:
- facebook/esm2_t6_8M_UR50D
- facebook/esm2_t30_150M_UR50D

Primary model for the initial experiments:
    facebook/esm2_t30_150M_UR50D

Embedding dimension:
    640

Planned representation:
mean pooling over amino-acid residue embeddings while excluding
special tokens and padding.

Embeddings will be calculated once per unique peptide sequence
and reused across downstream models.

## Initial modeling benchmark

1. Mean predictor
2. Ridge regression
3. Random Forest
4. XGBoost
5. k-mer regression
6. Frozen ESM-2 + Ridge
7. Frozen ESM-2 + MLP

Where applicable, compare:
- peptide only
- peptide + Gram context
- peptide + species context

Peptide modification features remain part of the peptide representation.

## Dataset split

Initial benchmark:
    data/processed/mic_gram_canonical_sequence_split.csv

The split is exact-sequence-disjoint between train, validation and test.

A stricter homology-cluster split will be evaluated separately later.

## Git

Track:
- source code
- configuration
- documentation
- pyproject.toml
- uv.lock

Do not commit:
- .venv
- Hugging Face cache
- ESM embeddings
- trained models
- checkpoints
