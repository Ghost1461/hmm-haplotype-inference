import numpy as np

from src.hmm import (
    STATES,
    N_STATES,
    get_log_initial_probabilities,
    get_log_transition_matrix,
    build_log_emission_matrix
)


def viterbi_decode(
    parent1,
    parent2,
    observations,
    switch_probability
):

    n_markers = len(observations)

    if n_markers == 0:
        raise ValueError("Observation sequence cannot be empty.")

    #(2,0)
    log_initial = get_log_initial_probabilities()

    #(2,2)
    log_transition = get_log_transition_matrix(
        switch_probability
    )

    #(120,2)
    log_emissions = build_log_emission_matrix(
        parent1,
        parent2,
        observations
    )

    #path's score
    dp = np.full(
        (n_markers, N_STATES),
        -np.inf
    )

    #which parent
    predecessor = np.full(
        (n_markers, N_STATES),
        -1,
        dtype=int
    )

    path = np.full(
        n_markers,
        -1,
        dtype=int
    )

    for j in range(N_STATES):

        dp[0, j] = (
            log_initial[j]
            + log_emissions[0, j]
        )

    for t in range(1, n_markers):#which marker

        for j in range(N_STATES):#which hidden state

            candidate_scores = (
                dp[t - 1, :]
                + log_transition[:, j]
            )

            best_previous_state = np.argmax(candidate_scores)

            dp[t, j] = (
                candidate_scores[best_previous_state]
                + log_emissions[t, j]
            )

            predecessor[t, j] = best_previous_state


    best_final_state = np.argmax(dp[-1, :])#best score's last node
    best_log_probability = dp[-1, best_final_state]#best score
    
    path[-1] = best_final_state
    for t in range(n_markers - 1, 0, -1):#start, stop, step

        path[t - 1] = predecessor[t, path[t]]


    predictions = []

    for state_index in path:

        predictions.append(STATES[state_index])

    return predictions, best_log_probability, dp, predecessor


if __name__ == "__main__":

    parent1 = ["G", "G", "G", "G", "G"]
    parent2 = ["T", "T", "T", "T", "T"]

    observations = ["G", "G", "T", ".", "G"]

    predictions, best_log_probability, dp, predecessor = viterbi_decode(
        parent1,
        parent2,
        observations,
        switch_probability=0.02
    )

    print("DP Table:")
    print(np.round(dp, 6))

    print("\nPredecessor Table:")
    print(predecessor)

    print("\nPredicted parental states:")
    print(predictions)

    print("\nBest log-probability:")
    print(best_log_probability)

    '''
    Üçüncü marker P2'yi desteklemesine rağmen algoritmamız P1 tahmin etti. 
    Çünkü bütün diziyi değerlendirdiğinde ebeveyn değiştirmek yerine bu gözlemi 
    olası bir genotyping error olarak değerlendirmek daha yüksek bir yol skoru sağladı.
    Dördüncü marker'da ise gözlem olmamasına rağmen P1 tahmini yapabildi.
    '''