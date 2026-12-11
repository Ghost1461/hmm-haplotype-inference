from pathlib import Path

import pandas as pd


def load_ground_truth(data_dir):

    data_dir = Path(data_dir)

    truth_df = pd.read_csv(
        data_dir / "truth.tsv",
        sep="\t"
    )

    assert len(truth_df) == 1440
    assert not truth_df.isnull().any().any()

    assert not truth_df.duplicated(
        subset=["offspring_id", "marker_id"]
    ).any()

    assert truth_df["source_parent"].isin(
        ["P1", "P2"]
    ).all()

    return truth_df


def load_predictions(predictions_dir):

    predictions_dir = Path(predictions_dir)

    predictions_s002 = pd.read_csv(
        predictions_dir / "predictions_s_0_02.csv"
    )

    predictions_s015 = pd.read_csv(
        predictions_dir / "predictions_s_0_15.csv"
    )

    for predictions, s in [
        (predictions_s002, 0.02),
        (predictions_s015, 0.15)
    ]:

        assert len(predictions) == 1440
        assert not predictions.isnull().any().any()

        assert predictions["switch_probability"].eq(s).all()

        assert predictions["predicted_parent"].isin(
            ["P1", "P2"]
        ).all()

        assert not predictions.duplicated(
            subset=["offspring_id", "marker_id"]
        ).any()

    predictions_df = pd.concat(
        [predictions_s002, predictions_s015],
        ignore_index=True
    )

    return predictions_df


def prepare_evaluation_data(predictions_df, truth_df):

    evaluation_df = predictions_df.merge(
        truth_df,
        on=["offspring_id", "marker_id"],
        how="left",
        validate="many_to_one"
    )

    assert len(evaluation_df) == len(predictions_df)
    assert not evaluation_df.isnull().any().any()

    assert not evaluation_df.duplicated(
        subset=[
            "offspring_id",
            "marker_id",
            "switch_probability"
        ]
    ).any()

    evaluation_df["is_correct"] = (
        evaluation_df["predicted_parent"]
        == evaluation_df["source_parent"]
    )

    evaluation_df["is_missing"] = (
        evaluation_df["observed_allele"] == "."
    )

    return evaluation_df


def calculate_overall_accuracy(evaluation_df):

    overall_accuracy = (
        evaluation_df
        .groupby("switch_probability")["is_correct"]
        .agg(["sum", "count", "mean"])
        .rename(columns={
            "sum": "correct_predictions",
            "count": "total_predictions",
            "mean": "accuracy"
        })
    )

    overall_accuracy["accuracy_percentage"] = (
        overall_accuracy["accuracy"] * 100
    )

    return overall_accuracy


def calculate_observation_accuracy(evaluation_df):

    grouped_accuracy = (
        evaluation_df
        .groupby(
            ["switch_probability", "is_missing"]
        )["is_correct"]
        .agg(["sum", "count", "mean"])
        .rename(columns={
            "sum": "correct_predictions",
            "count": "total_predictions",
            "mean": "accuracy"
        })
        .reset_index()
    )

    grouped_accuracy["accuracy_percentage"] = (
        grouped_accuracy["accuracy"] * 100
    )

    grouped_accuracy["observation_type"] = (
        grouped_accuracy["is_missing"]
        .map({
            False: "Observed",
            True: "Missing"
        })
    )

    return grouped_accuracy


def build_accuracy_comparison(
    overall_accuracy,
    grouped_accuracy
):

    accuracy_comparison = grouped_accuracy.pivot(
        index="switch_probability",
        columns="observation_type",
        values="accuracy_percentage"
    )

    accuracy_comparison["Overall"] = (
        overall_accuracy["accuracy_percentage"]
    )

    accuracy_comparison = accuracy_comparison.reindex(
        columns=["Overall", "Observed", "Missing"]
    )

    return accuracy_comparison


def calculate_offspring_accuracy(evaluation_df):

    offspring_accuracy = (
        evaluation_df
        .groupby(
            ["switch_probability", "offspring_id"]
        )["is_correct"]
        .agg(["sum", "count", "mean"])
        .rename(columns={
            "sum": "correct_predictions",
            "count": "total_predictions",
            "mean": "accuracy"
        })
        .reset_index()
    )

    offspring_accuracy["accuracy_percentage"] = (
        offspring_accuracy["accuracy"] * 100
    )

    offspring_accuracy["incorrect_predictions"] = (
        offspring_accuracy["total_predictions"]
        - offspring_accuracy["correct_predictions"]
    )

    return offspring_accuracy


def build_offspring_comparison(offspring_accuracy):

    offspring_comparison = offspring_accuracy.pivot(
        index="offspring_id",
        columns="switch_probability",
        values="accuracy_percentage"
    )

    offspring_comparison = offspring_comparison.rename(
        columns={
            0.02: "s_0.02",
            0.15: "s_0.15"
        }
    )

    offspring_comparison["difference"] = (
        offspring_comparison["s_0.02"]
        - offspring_comparison["s_0.15"]
    )

    return offspring_comparison


def count_switches(states):

    switch_count = 0

    for t in range(1, len(states)):

        if states[t] != states[t - 1]:

            switch_count += 1

    return switch_count


def calculate_switch_counts(evaluation_df):

    switch_records = []

    for (s, offspring_id), group in evaluation_df.groupby(
        ["switch_probability", "offspring_id"]
    ):

        group = group.sort_values("position_bp")

        true_states = group["source_parent"].tolist()

        predicted_states = (
            group["predicted_parent"].tolist()
        )

        true_switches = count_switches(true_states)

        inferred_switches = count_switches(
            predicted_states
        )

        switch_records.append({
            "switch_probability": s,
            "offspring_id": offspring_id,
            "true_switches": true_switches,
            "inferred_switches": inferred_switches,
            "switch_difference": (
                inferred_switches - true_switches
            ),
            "absolute_switch_error": abs(
                inferred_switches - true_switches
            )
        })

    return pd.DataFrame(switch_records)


def calculate_switch_summary(switch_df):

    switch_summary = (
        switch_df
        .groupby("switch_probability")
        .agg(
            total_true_switches=("true_switches", "sum"),
            total_inferred_switches=(
                "inferred_switches", "sum"
            ),
            mean_true_switches=("true_switches", "mean"),
            mean_inferred_switches=(
                "inferred_switches", "mean"
            ),
            mean_absolute_switch_error=(
                "absolute_switch_error", "mean"
            )
        )
    )

    return switch_summary


def build_switch_comparison(switch_df):

    switch_comparison = switch_df.pivot(
        index="offspring_id",
        columns="switch_probability",
        values="inferred_switches"
    )

    switch_comparison = switch_comparison.rename(
        columns={
            0.02: "Inferred (s=0.02)",
            0.15: "Inferred (s=0.15)"
        }
    )

    switch_comparison["Ground Truth"] = (
        switch_df[
            switch_df["switch_probability"] == 0.02
        ]
        .set_index("offspring_id")["true_switches"]
    )

    switch_comparison = switch_comparison[
        [
            "Ground Truth",
            "Inferred (s=0.02)",
            "Inferred (s=0.15)"
        ]
    ]

    return switch_comparison