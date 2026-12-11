from pathlib import Path
import argparse

from src.evaluation import (
    load_ground_truth,
    load_predictions,
    prepare_evaluation_data,
    calculate_overall_accuracy,
    calculate_observation_accuracy,
    build_accuracy_comparison,
    calculate_offspring_accuracy,
    build_offspring_comparison,
    calculate_switch_counts,
    calculate_switch_summary,
    build_switch_comparison
)


PROJECT_ROOT = Path(__file__).resolve().parent.parent

DATA_DIR = PROJECT_ROOT / "data - parental_blocks"

PREDICTIONS_DIR = PROJECT_ROOT / "results" / "predictions"

TABLES_DIR = PROJECT_ROOT / "results" / "tables"


def main():

    parser = argparse.ArgumentParser(
        description="Evaluate parental haplotype predictions."
    )

    parser.add_argument(
        "--data-dir",
        type=Path,
        default=DATA_DIR
    )

    parser.add_argument(
        "--predictions-dir",
        type=Path,
        default=PREDICTIONS_DIR
    )

    args = parser.parse_args()

    # Load data
    truth_df = load_ground_truth(args.data_dir)

    predictions_df = load_predictions(
        args.predictions_dir
    )

    evaluation_df = prepare_evaluation_data(
        predictions_df,
        truth_df
    )

    # Accuracy calculations
    overall_accuracy = calculate_overall_accuracy(
        evaluation_df
    )

    grouped_accuracy = calculate_observation_accuracy(
        evaluation_df
    )

    accuracy_comparison = build_accuracy_comparison(
        overall_accuracy,
        grouped_accuracy
    )

    # Offspring analysis
    offspring_accuracy = calculate_offspring_accuracy(
        evaluation_df
    )

    offspring_comparison = build_offspring_comparison(
        offspring_accuracy
    )

    # Switch analysis
    switch_df = calculate_switch_counts(evaluation_df)

    switch_summary = calculate_switch_summary(switch_df)

    switch_comparison = build_switch_comparison(switch_df)

    # Display results
    print("\nACCURACY COMPARISON")
    print(accuracy_comparison.round(3))

    print("\nOFFSPRING ACCURACY")
    print(offspring_comparison.round(3))

    print("\nSWITCH SUMMARY")
    print(switch_summary.round(3).to_string())

    print("\nSWITCH COMPARISON")
    print(switch_comparison)

    # Save tables
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    overall_accuracy.to_csv(
        TABLES_DIR / "overall_accuracy.csv"
    )

    grouped_accuracy.to_csv(
        TABLES_DIR / "observed_missing_accuracy.csv",
        index=False
    )

    accuracy_comparison.to_csv(
        TABLES_DIR / "accuracy_comparison.csv"
    )

    offspring_accuracy.to_csv(
        TABLES_DIR / "offspring_accuracy.csv",
        index=False
    )

    offspring_comparison.to_csv(
        TABLES_DIR / "offspring_comparison.csv"
    )

    switch_df.to_csv(
        TABLES_DIR / "offspring_switch_counts.csv",
        index=False
    )

    switch_summary.to_csv(
        TABLES_DIR / "switch_summary.csv"
    )

    switch_comparison.to_csv(
        TABLES_DIR / "switch_comparison.csv"
    )

    evaluation_df.to_csv(
        TABLES_DIR / "marker_level_evaluation.csv",
        index=False
    )

    print("\nEvaluation completed successfully.")


if __name__ == "__main__":
    main()