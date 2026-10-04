# Environments

## The CPU environment (everything in v0)

```bash
conda env create -f env/environment.yml
conda activate cellfidelity
pip install -e .
make test          # 13 tests, ~30s, confirms the install
```

`pip install -e .` is a separate step rather than a `pip:` block inside the YAML,
because conda resolves that block relative to the working directory rather than
the file, which silently installs the wrong thing when you run it from anywhere
but the repo root.

**This environment has not been solved anywhere yet.** It was written without
access to a conda installation, so treat the first `conda env create` as the
real test. If it fails, the likely culprits are the `python=3.11` pin against a
`scanpy` build, or your conda picking up `defaults` alongside `conda-forge`.

## On the BU SCC

```bash
module load miniconda
conda env create -f env/environment.yml -p /projectnb/<your_project>/envs/cellfidelity
conda activate /projectnb/<your_project>/envs/cellfidelity
```

Put the env under `/projectnb`, not `$HOME`. A conda env is tens of thousands of
small files and will eat a home quota quickly; `/projectnb` also keeps it
readable by the rest of the lab.

Set `CONDA_PKGS_DIRS` to a project path too, or the package cache lands in your
home directory anyway:

```bash
export CONDA_PKGS_DIRS=/projectnb/<your_project>/.conda_pkgs
```

### Running the density QC

The HLCA core (584,900 cells) opens in backed mode and reads `obs` only, so it
runs on a login node in seconds. The full atlas (~2.3M cells) has a larger `obs`
and is better submitted:

```bash
qsub scripts/run_density_qc.qsub        # SGE, which is what SCC uses
```

Check `scripts/run_density_qc.qsub` and set the project name before submitting.

## The GPU environment (not yet needed)

Deliberately not shipped as a file. scVI, UCE and SCimilarity all need torch
built against the cluster's CUDA, and a `environment-gpu.yml` written blind
would pin a CUDA version that does not match SCC's modules — which looks
authoritative and wastes an afternoon.

When that step arrives:

1. `module avail cuda` on SCC and note the version the GPU queue actually
   provides.
2. Install torch from the matching index (`pip install torch --index-url
   https://download.pytorch.org/whl/cu<version>`), confirm
   `torch.cuda.is_available()` on a GPU node, and only then add `scvi-tools`.
3. UCE and SCimilarity each ship their own install instructions and model
   weights; keep them in a separate env from this one so a broken foundation-
   model install cannot take down the QC.

Nothing in `cellfidelity` imports torch, so the CPU environment stays valid
regardless of what happens in the GPU one.
