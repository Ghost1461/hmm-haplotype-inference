from pathlib import Path

import pandas as pd

#Read tsv files
def load_data(data_dir):

    data_dir = Path(data_dir)

    markers_path = data_dir / "markers.tsv"
    calls_path = data_dir / "calls.tsv"

    markers_df = pd.read_csv(markers_path, sep="\t")
    calls_df = pd.read_csv(calls_path, sep="\t")

    return markers_df, calls_df


#Data validation
#By using `assert`, we ensure that the program stops if a given condition is not met.
def validate_data(markers_df, calls_df):

    # Check dataset size
    assert len(markers_df) == 120
    assert len(calls_df) == 1440

    # Check missing values
    assert not markers_df.isnull().any().any()
    assert not calls_df.isnull().any().any()

    # Check unique identifiers
    assert markers_df["marker_id"].nunique() == 120
    assert calls_df["offspring_id"].nunique() == 12

    # Check duplicates
    assert not markers_df.duplicated(
        subset=["marker_id"]
    ).any()

    assert not calls_df.duplicated(
        subset=["offspring_id", "marker_id"]
    ).any()

    # Check marker coverage
    markers_per_offspring = (
        calls_df.groupby("offspring_id")["marker_id"]
        .nunique()
    )

    assert (markers_per_offspring == 120).all()

    # Check marker consistency
    assert set(calls_df["marker_id"]) == set(
        markers_df["marker_id"]
    )

    # Check unique genomic positions
    assert markers_df["position_bp"].is_unique

    # Check parental allele differences
    assert (
        markers_df["parent1_allele"]
        != markers_df["parent2_allele"]
    ).all()

    # Check valid DNA bases
    valid_bases = {"A", "T", "G", "C"}

    assert markers_df["parent1_allele"].isin(
        valid_bases
    ).all()

    assert markers_df["parent2_allele"].isin(
        valid_bases
    ).all()


#Sequence Preparation
def prepare_sequences(markers_df, calls_df):

    merged_df = calls_df.merge(
        markers_df,
        on="marker_id",
        how="left",
        validate="many_to_one"
    )

    assert len(merged_df) == len(calls_df)
    assert not merged_df.isnull().any().any()

    # Validate observed alleles
    valid_observations = (
        (merged_df["observed_allele"] ==
         merged_df["parent1_allele"])
        |
        (merged_df["observed_allele"] ==
         merged_df["parent2_allele"])
        |
        (merged_df["observed_allele"] == ".")
    )

    assert valid_observations.all()

    # Sort by offspring and genomic position
    merged_df = (
        merged_df
        .sort_values(["offspring_id", "position_bp"])
        .reset_index(drop=True)
    )

    offspring_sequences = {}

    for offspring_id, group in merged_df.groupby("offspring_id"):

        offspring_sequences[offspring_id] = {
            "marker_ids": group["marker_id"].tolist(),
            "positions": group["position_bp"].tolist(),
            "parent1": group["parent1_allele"].tolist(),
            "parent2": group["parent2_allele"].tolist(),
            "observations": group["observed_allele"].tolist()
        }

    return offspring_sequences


#All-in-one method
def load_offspring_sequences(data_dir):

    markers_df, calls_df = load_data(data_dir)

    validate_data(markers_df, calls_df)

    offspring_sequences = prepare_sequences(
        markers_df,
        calls_df
    )

    return offspring_sequences


#For tests
if __name__ == "__main__":

    project_root = Path(__file__).resolve().parent.parent

    data_dir = project_root / "data - parental_blocks"

    sequences = load_offspring_sequences(data_dir)

    print("Data loaded successfully.")
    print("Number of offspring:", len(sequences))

    print("\nY07 sequence preview:")

    print("Parent 1:", sequences["Y07"]["parent1"][:10])
    print("Parent 2:", sequences["Y07"]["parent2"][:10])
    print("Observations:", sequences["Y07"]["observations"][:10])

    print(
        "\nSequence length:",
        len(sequences["Y07"]["observations"])
    )