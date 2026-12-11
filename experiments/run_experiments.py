import argparse
'''
Bu kütüphane sayesinde ileride terminalden dataset 
yolunu veya deney parametrelerini belirleyebileceğiz. 
'''

from pathlib import Path
import pandas as pd
from src.data_loader import load_offspring_sequences
from src.viterbi import viterbi_decode


PROJECT_ROOT = Path(__file__).resolve().parent.parent

DATA_DIR = PROJECT_ROOT / "data - parental_blocks"

RESULTS_DIR = PROJECT_ROOT / "results"

PREDICTIONS_DIR = RESULTS_DIR / "predictions"

SWITCH_PROBABILITIES = [0.02, 0.15]



def count_switches(predictions):

    switch_count = 0

    for t in range(1, len(predictions)):

        if predictions[t] != predictions[t - 1]:

            switch_count += 1

    return switch_count


def run_experiment(
    offspring_sequences,
    switch_probability
):

    prediction_records = []#marker-level prediction
    summary_records = []#offspring-level summary

    for offspring_id, sequence in offspring_sequences.items():#x12

        predictions, best_log_probability, _, _ = (
            viterbi_decode(
                sequence["parent1"],
                sequence["parent2"],
                sequence["observations"],
                switch_probability=switch_probability
            )
        )

        assert len(predictions) == len(sequence["marker_ids"])

        # Store marker-level predictions
        for t in range(len(predictions)):#x120 for each offspring(x1440 for total)

            prediction_records.append({
                "offspring_id": offspring_id,
                "marker_id": sequence["marker_ids"][t],
                "position_bp": sequence["positions"][t],
                "observed_allele": sequence["observations"][t],
                "predicted_parent": predictions[t],
                "switch_probability": switch_probability
            })

        # Store offspring-level summary
        summary_records.append({
            "offspring_id": offspring_id,
            "switch_probability": switch_probability,
            "n_markers": len(predictions),
            "inferred_switches": count_switches(predictions),
            "best_log_probability": best_log_probability
        })

    predictions_df = pd.DataFrame(prediction_records)

    summary_df = pd.DataFrame(summary_records)

    return predictions_df, summary_df



def validate_experiment_results(
    predictions_df,
    summary_df
):

    assert len(predictions_df) == 1440
    assert len(summary_df) == 12

    assert not predictions_df.isnull().any().any()
    assert not summary_df.isnull().any().any()

    assert not predictions_df.duplicated(
        subset=["offspring_id", "marker_id"]
    ).any()

    assert predictions_df["predicted_parent"].isin(
        ["P1", "P2"]
    ).all()

    assert (
        predictions_df.groupby("offspring_id")
        .size() == 120
    ).all()

    assert summary_df["inferred_switches"].between(
        0, 119
    ).all()

    print("Experiment validation passed.")



def save_experiment_results(
    predictions_df,
    summary_df,
    switch_probability
):

    PREDICTIONS_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    tag = str(switch_probability).replace(".", "_")#for naming

    predictions_path = (
        PREDICTIONS_DIR / f"predictions_s_{tag}.csv"
    )

    summary_path = (
        PREDICTIONS_DIR / f"summary_s_{tag}.csv"
    )

    predictions_df.to_csv(
        predictions_path,
        index=False
    )

    summary_df.to_csv(
        summary_path,
        index=False
    )

    print("Predictions saved:", predictions_path)
    print("Summary saved:", summary_path)




def main():

    #it makes our project more professional and reproducible
    parser = argparse.ArgumentParser(
        description="Run parental haplotype inference experiments."
    )

    parser.add_argument(
        "--data-dir",
        type=Path,
        default=DATA_DIR
    )

    args = parser.parse_args()

    offspring_sequences = load_offspring_sequences(
        args.data_dir
    )
    #Exampe -> python -m experiments.run_experiments --data-dir "data/my_dataset"

    print("Dataset loaded successfully.")
    print("Number of offspring:", len(offspring_sequences))

    for s in SWITCH_PROBABILITIES:

        print("\n" + "=" * 50)
        print(f"Running experiment: s = {s}")
        print("=" * 50)

        predictions_df, summary_df = run_experiment(
            offspring_sequences,
            switch_probability=s
        )

        validate_experiment_results(
            predictions_df,
            summary_df
        )

        save_experiment_results(
            predictions_df,
            summary_df,
            switch_probability=s
        )

        print(
            "Total predictions:",
            len(predictions_df)
        )

        print(
            "Total inferred switches:",
            summary_df["inferred_switches"].sum()
        )

        print(
            "Mean inferred switches:",
            summary_df["inferred_switches"].mean()
        )

    print("\nAll experiments completed successfully.")


if __name__ == "__main__":

    main()