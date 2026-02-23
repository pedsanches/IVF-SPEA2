# IVF-SPEA2

**In Vitro Fertilization operator for the Strength Pareto Evolutionary Algorithm 2**

An enhanced multi-objective evolutionary algorithm that integrates an IVF-inspired operator into SPEA2. Built on the [PlatEMO](https://github.com/BIMK/PlatEMO) platform.

## 📋 Prerequisites

- **MATLAB** R2020b+ (or GNU Octave 7+)
- **Python** 3.10+
- **LaTeX** (texlive-full + latexmk) — for paper compilation only

## 🚀 Quick Start

### 1. Setup Python Environment

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### 2. Run MATLAB Experiments

Open MATLAB, navigate to the project root, and run:

```matlab
% Add PlatEMO to path
addpath(genpath('src/matlab/lib/PlatEMO'));

% Add IVF-SPEA2 algorithm
addpath('src/matlab/ivf_spea2');

% Launch PlatEMO GUI
platemo
```

Or run experiments programmatically:

```matlab
addpath(genpath('src/matlab/lib/PlatEMO'));
addpath('src/matlab/ivf_spea2');
run('src/matlab/lib/PlatEMO/run_experiment.m');
```

### 3. Analyze Results

```bash
source .venv/bin/activate
python src/python/analysis/script.py
```

### 4. Run Tests

```bash
# MATLAB tests
matlab -batch "run('tests/matlab/run_tests.m')"

# Python tests
python -m pytest tests/python/ -v
```

### 5. Compile Paper

```bash
cd paper && make
```

## 📁 Project Structure

```
ivfspea2/
├── config/                  # Configuration files
├── data/
│   ├── processed/           # Processed metric CSV files
│   ├── raw/                 # Raw experiment output (gitignored)
│   └── temp/                # Temporary data (gitignored)
├── docs/                    # Documentation & manuals
├── paper/                   # LaTeX paper source
├── results/
│   ├── figures/             # Generated plots (gitignored)
│   └── metrics/             # Computed metrics
├── src/
│   ├── matlab/
│   │   ├── ivf_spea2/       # IVF-SPEA2 algorithm (core)
│   │   │   ├── IVFSPEA2.m   # Main algorithm class
│   │   │   ├── IVF.m        # IVF operator
│   │   │   ├── CalFitness.m # SPEA2 fitness calculation
│   │   │   └── EnvironmentalSelection.m
│   │   └── lib/PlatEMO/     # PlatEMO framework
│   └── python/
│       └── analysis/        # Analysis & visualization scripts
├── tests/
│   ├── matlab/              # MATLAB unit tests
│   └── python/              # Python unit tests (pytest)
├── .gitignore
├── Makefile
├── README.md
└── requirements.txt
```

## 📊 Algorithm Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| C | 0.11 | Collection rate (fraction of population) |
| R | 0.1 | IVF trigger ratio |
| M | 0.5 | Fraction of mothers to mutate |
| V | 0.5 | Fraction of decision variables to mutate |
| Cycles | 3 | Maximum IVF cycles per generation |
| N_Offspring | 1 | Offspring per crossover |
| EARN | 0 | 0: EAR mode, 1: EARN mode |
| N_Obj_Limit | 0 | Father selection limit |

## 🧭 Submission Alignment Docs

For the current submission rerun and evidence alignment workflow:

- `docs/submission_rerun_protocol.md` — frozen protocol, integrity rules, and acceptance criteria.
- `docs/submission_progress_plan.md` — progress planning, workstreams, risks, and execution cadence.
- `scripts/monitor_submission_progress.sh` — offline progress monitor for isolated submission runs.

## 📖 References

- E. Zitzler, M. Laumanns, and L. Thiele, *SPEA2: Improving the Strength Pareto Evolutionary Algorithm*, 2001.
- Ye Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, *PlatEMO: A MATLAB platform for evolutionary multi-objective optimization*, IEEE CIM, 2017, 12(4): 73-87.

## 📄 License

This project uses PlatEMO for research purposes. See PlatEMO's license for details.
