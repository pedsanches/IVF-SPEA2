# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

IVF-SPEA2 is a research project implementing an enhanced multi-objective evolutionary algorithm that integrates an IVF-inspired operator into SPEA2. It is built on the [PlatEMO](https://github.com/BIMK/PlatEMO) framework. The project includes the algorithm implementation (MATLAB), analysis pipeline (Python), and the manuscript (LaTeX).

## Commands

### Setup
```bash
make setup          # Create Python venv and install dependencies
# or manually:
python -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt
```

### Testing
```bash
make test                                        # Run all Python tests
python -m pytest tests/python/ -v               # Run Python tests (single suite)
python -m pytest tests/python/test_analysis.py -v  # Run a single test file
matlab -batch "run('tests/matlab/run_tests.m')" # Run MATLAB unit tests
```

### Analysis
```bash
make analysis                                           # Generate all analysis outputs
python src/python/analysis/compute_iqr_tables.py       # Generate IQR tables
python src/python/analysis/script.py                   # Main analysis runner
```

### Paper
```bash
cd paper && make        # Compile LaTeX → paper/build/sn-article.pdf
cd paper && make clean  # Remove build artifacts
cd paper && make view   # Open compiled PDF
```

### MATLAB Experiments
```matlab
% In MATLAB (from project root):
addpath(genpath('src/matlab/lib/PlatEMO'));
run('experiments/run_ivfspea2_all_benchmarks_submission.m');  % Full submission run
run('experiments/validate_ivfspea2_submission_matrix.m');      % Validate results
```

## Architecture

### Canonical Implementation Path
The canonical algorithm lives at:
```
src/matlab/lib/PlatEMO/Algorithms/Multi-objective optimization/IVF-SPEA2/
```
`src/matlab/ivf_spea2/` is a **legacy mirror** — do NOT add it to the MATLAB path for canonical runs, as it will shadow the correct classes. Verify path precedence with `which IVFSPEA2 -all` inside MATLAB; the canonical path must appear first.

### Algorithm Components (MATLAB)
- **IVFSPEA2.m** — Main PlatEMO ALGORITHM subclass. Runs the IVF phase then standard SPEA2 GA operators each generation.
- **IVF.m** — IVF operator: collection phase (selects mothers/father), EAR/EARN mutation, SBX crossover.
- **CalFitness.m** — SPEA2 fitness: computes strength S(i), raw fitness R(i), and k-NN distance density D(i).
- **EnvironmentalSelection.m** — Selects archive by fitness < 1 (non-dominated), with distance-based truncation if over capacity.

Ablation variants in sibling directories: `IVFSPEA2-ABL-1C`, `IVFSPEA2-ABL-4C`, `IVFSPEA2-ABL-DOM`.

### Key Algorithm Parameters (defaults for submission)
| Parameter | Default | Description |
|-----------|---------|-------------|
| C | 0.11 | Collection rate |
| R | 0.10 | IVF trigger ratio |
| M | 0.5 | Fraction of mothers to mutate |
| V | 0.5 | Fraction of decision variables to mutate |
| Cycles | 3 | Max IVF cycles per generation |

### Data Pipeline
```
MATLAB experiments → data/raw/          (gitignored, .mat files)
Python analysis   → data/processed/    (consolidated CSVs)
                  → results/figures/   (plots, gitignored)
                  → results/tables/    (LaTeX tables)
Paper build       → paper/build/       (gitignored PDF)
```

### Python Analysis (`src/python/analysis/`)
Scripts consume `data/processed/` CSVs and produce `results/`. Key scripts: `compute_iqr_tables.py`, `gen_graph.py`, `plot_sensitivity.py`, `analyze_engineering.py`, `script.py` (main runner). Uses `pymatreader` to load `.mat` files directly where needed.

### Submission Protocol
The frozen submission run is documented in `docs/submission_rerun_protocol.md`. Key invariants:
- Run IDs: **2001–2100** (isolated from historical runs)
- Tag: `SUB20260218`
- 52 benchmark configurations (51 synthetic ZDT/DTLZ/WFG/MaF + RWMOP9 engineering) × 100 runs each
- RWMOP9 requires special processing via `experiments/process_rwmop9.m` (empirical Pareto front for IGD)
- Progress monitoring: `scripts/monitor_submission_progress.sh`
