	1-biological_background

# Parental Haplotype Inference Using Hidden Markov Models

## Project Overview

This project was developed as part of the CME 4425 – Introduction to Bioinformatics Algorithms course at Dokuz Eylül University.

The objective is to reconstruct parental haplotype blocks from noisy and incomplete genetic observations using a two-state Hidden Markov Model (HMM) and the Viterbi algorithm.

The Viterbi algorithm was implemented from scratch in Python using dynamic programming and log-space probability calculations, without relying on external HMM libraries.

## Dataset

The provided synthetic dataset contains:

- 2 parental haplotypes
- 12 haploid offspring
- 120 genetic markers per offspring
- 1,440 genetic observations

The dataset consists of three TSV files:

| File            | Description                                                |
| --------------- | ---------------------------------------------------------- |
| `markers.tsv` | Genetic marker positions and parental alleles              |
| `calls.tsv`   | Observed offspring alleles, including missing observations |
| `truth.tsv`   | Ground-truth parental origins used for evaluation          |

Missing observations are represented by the `.` character and are preserved during inference.

Ground-truth parental states are excluded from the inference process and used only for evaluation.

## Methodology

The Hidden Markov Model consists of two hidden states:

- P1: Parental origin from Parent 1
- P2: Parental origin from Parent 2

The model uses the following probability parameters:

| Parameter                           | Value                   |
| ----------------------------------- | ----------------------- |
| Initial probabilities               | 0.5 for each state      |
| Matching allele emission            | 0.95                    |
| Mismatching allele emission         | 0.05                    |
| Missing observation emission factor | 1.0                     |
| Switch probability                  | 0.02 and 0.15           |
| Stay probability                    | 1 − switch probability |

The Viterbi implementation includes:

- Log-space probability calculations
- Dynamic programming
- Predecessor tracking
- Initialization and recurrence
- Termination and traceback
- Deterministic tie-breaking with P1 priority

Each offspring is decoded independently after sorting genetic markers according to their genomic positions.

## Experimental Design

Two experiments were conducted using different switch probabilities:

- Experiment 1: s = 0.02
- Experiment 2: s = 0.15

All other model parameters and input sequences were kept identical.

A total of 2,880 marker-level predictions were generated across both experiments.

## Results

| Metric                   | s = 0.02 | s = 0.15 |
| ------------------------ | -------: | -------: |
| Overall accuracy         |  98.889% |  98.542% |
| Observed marker accuracy |  99.280% |  98.960% |
| Missing marker accuracy  |  96.316% |  95.789% |

The lower switch probability achieved slightly higher accuracy across all three evaluation categories.

The results indicate that the implemented HMM can effectively reconstruct parental haplotype states despite missing and potentially noisy genetic observations.

Additional evaluations include per-offspring accuracy, true and inferred parental switch counts, and comparative haplotype visualizations.

## Results Visualization

### Accuracy Comparison

![Accuracy Comparison](results/figures/accuracy_comparison.png)

### Per-Offspring Accuracy

![Per-Offspring Accuracy](results/figures/offspring_accuracy.png)

### Parental Switch Comparison

![Parental Switch Comparison](results/figures/parental_switch_comparison.png)

### True vs. Inferred Haplotype Blocks

![Haplotype Comparison](results/figures/y07_haplotype_comparison.png)

## Project Structure

```
hmm-haplotype-inference/
├── data - parental_blocks/
│   ├── calls.tsv
│	├──	markers.tsv
│   └──	truth.tsv
├── src/
│   ├── __init__.py
│   ├── data_loader.py
│   ├── hmm.py
│   ├── viterbi.py
│   └── evaluation.py
├── experiments/
│   ├── __init__.py
│   ├── run_experiments.py
│   └── evaluate_experiments.py
├── tests/
│   └── test_viterbi.py
├── notebooks/
│	├──	1-biological_background.ipynb
│   ├──	2-algorithm_learning.ipynb
│   ├── 3_dataset_exploration.ipynb
│   ├── 4_viterbi_inference.ipynb
│   └── 5_evaluation.ipynb
├── results/
│   ├── predictions/
│   ├── tables/
│   └── figures/
├── report/
├── requirements.txt
├── README.md
└── .gitignore
```

## Usage

### Run Inference Experiments

```bash
python -m experiments.run_experiments
```

Alternatively, specify a custom dataset directory:

```bash
python -m experiments.run_experiments --data-dir data/parental_blocks
```

Prediction files are generated inside `results/predictions/`.

### Evaluate Predictions

```bash
python -m experiments.evaluate_experiments
```

Evaluation tables are generated inside `results/tables/`.

### Generate Visualizations

Open and execute the following notebook from top to bottom:

```
notebooks/5_evaluation.ipynb
```

Generated figures are stored inside `results/figures/`.

### Run Correctness Tests

```bash
python -m pytest tests/ -v
```

## Algorithm Validation

The Viterbi implementation was validated using:

- Instructor-provided correctness example
- Single-parent observation sequences
- Parental switch scenarios
- Missing observation scenarios
- Single-marker sequences
- Tie-breaking scenarios
- Invalid input handling
- Brute-force optimal path comparison

These tests verify the dynamic programming calculations and traceback implementation on the tested scenarios.

## Computational Complexity

For a sequence containing T markers and K hidden states, the Viterbi algorithm has:

- Time complexity: O(TK²)
- Space complexity: O(TK)

Since the model contains only two hidden states, both time and space requirements grow linearly with the number of genetic markers.

## Reproducibility

The inference and evaluation pipelines are deterministic. No randomized training or sampling procedures are used.

The experiments can be reproduced using the provided dataset, probability parameters, source code, and execution commands.

## Technologies

- Python
- NumPy
- Pandas
- Matplotlib
- Jupyter Notebook
- Pytest
- Git and GitHub

## Academic Context

Dokuz Eylül University
Department of Computer Engineering
CME 4425 – Introduction to Bioinformatics Algorithms

Topic 24 – Trace Parental Haplotype Blocks with a Hidden Markov Model

Academic Year: 2026–2027
