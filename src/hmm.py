import numpy as np

STATES = ("P1", "P2")

N_STATES = len(STATES)

def get_log_initial_probabilities():

    initial_probabilities = np.array([0.5, 0.5])

    #Burada np.log() array içerisindeki bütün elemanların doğal logaritmasını ayrı ayrı hesaplar.
    return np.log(initial_probabilities)

# 0.15/0.85 | 0.98/0.02
def get_log_transition_matrix(switch_probability):

    if not 0 < switch_probability < 1:
        raise ValueError(
            "Switch probability must be between 0 and 1."
        )

    s = switch_probability

    transition_matrix = np.array([
        [1 - s, s],
        [s, 1 - s]
    ])

    return np.log(transition_matrix)

# 1 | 0.95 | 0.05
def get_log_emission_probability(
    observed_allele,
    parental_allele
):

    if observed_allele == ".":
        return 0.0

    if observed_allele == parental_allele:
        return np.log(0.95)

    return np.log(0.05)


#Main Function(calculates emission values for a offspring)
def build_log_emission_matrix(
    parent1,
    parent2,
    observations
):

    n_markers = len(observations)

    if not len(parent1) == len(parent2) == n_markers:
        raise ValueError(
            "All sequences must have the same length."
        )

    log_emissions = np.zeros((n_markers, N_STATES))

    for t in range(n_markers):

        log_emissions[t, 0] = get_log_emission_probability(
            observations[t],
            parent1[t]
        )

        log_emissions[t, 1] = get_log_emission_probability(
            observations[t],
            parent2[t]
        )

    return log_emissions


#For tests
if __name__ == "__main__":

    parent1 = ["G", "G", "G", "G", "G"]
    parent2 = ["T", "T", "T", "T", "T"]

    observations = ["G", "G", "T", ".", "G"]

    print("Hidden states:")
    print(STATES)

    print("\nLog-initial probabilities:")
    print(get_log_initial_probabilities())

    print("\nLog-transition matrix (s=0.02):")
    print(get_log_transition_matrix(0.02))

    print("\nLog-transition matrix (s=0.15):")
    print(get_log_transition_matrix(0.15))

    print("\nLog-emission matrix:")
    print(
        build_log_emission_matrix(
            parent1,
            parent2,
            observations
        )
    )