# Parental Haplotype Inference Using Hidden Markov Models

## Project Overview

This project aims to infer parental haplotype blocks from noisy and incomplete genetic marker observations using a Hidden Markov Model (HMM) and a from-scratch implementation of the Viterbi algorithm.

The project is developed as part of the CME 4425 – Introduction to Bioinformatics Algorithms course at Dokuz Eylül University.

## Biological Motivation

Genetic observations may contain measurement errors or missing values, making it difficult to determine the parental origin of individual chromosomal regions. By considering dependencies between neighboring genetic markers, probabilistic sequence models can help distinguish isolated observation errors from actual changes in parental origin.

## Objectives

- Understand Hidden Markov Models and probabilistic sequence modeling.
- Implement the Viterbi algorithm from scratch using log-space computations.
- Infer parental states from noisy and missing genetic observations.
- Investigate the effect of different transition probabilities.
- Evaluate and visualize the inferred parental haplotype blocks.

## Dataset

The project uses a synthetic teaching dataset provided as part of the course assignment. It contains 120 equally spaced genetic markers, two parents, and 12 haploid offspring.

| File | Description |
|---|---|
| `markers.tsv` | Marker positions and parental alleles |
| `calls.tsv` | Observed alleles for each offspring and marker |
| `truth.tsv` | Ground-truth parental origins for evaluation |

Missing observations are represented by a period (`.`). Ground-truth labels will only be used after inference is completed.

## Methodology

The proposed approach uses a two-state Hidden Markov Model:

- **P1:** Parental origin from Parent 1.
- **P2:** Parental origin from Parent 2.

The model uses equal initial state probabilities, predefined emission probabilities, and configurable transition probabilities.

The Viterbi algorithm will be implemented using dynamic programming, log-space probability calculations, and traceback to recover the most likely parental state sequence for each offspring.

## Experimental Design

Two configurations will be investigated:

| Experiment | Switch Probability | Stay Probability |
|---|---:|---:|
| Experiment 1 | 0.02 | 0.98 |
| Experiment 2 | 0.15 | 0.85 |

The emission probability is set to 0.95 for a matching parental allele and 0.05 for the other parental allele. Missing observations provide no emission preference between the two states.

## Evaluation

The following measures will be used:

- Accuracy at observed markers.
- Accuracy at missing markers.
- Number of inferred and actual parental switches.
- Visual comparison of predicted and ground-truth state sequences.

A correctness test based on the assignment's worked example will also be implemented.

## Repository Structure

```
hmm-haplotype-inference/
├── data/
│   └── parental_blocks/
├── notebooks/
├── src/
├── tests/
├── experiments/
├── results/
├── report/
├── requirements.txt
├── .gitignore
└── README.md
```
