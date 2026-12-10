import numpy as np
import pytest

from itertools import product

from src.viterbi import viterbi_decode

def test_instructor_example():

    parent1 = ["G"] * 5
    parent2 = ["T"] * 5

    observations = ["G", "G", "T", ".", "G"]

    # _ = we dont use these variables
    predictions, _, _, _ = viterbi_decode(
        parent1,
        parent2,
        observations,
        switch_probability=0.02
    )

    assert predictions == ["P1"] * 5


def test_all_p1_observations():

    parent1 = ["G"] * 10
    parent2 = ["T"] * 10

    observations = ["G"] * 10

    predictions, _, _, _ = viterbi_decode(
        parent1,
        parent2,
        observations,
        switch_probability=0.02
    )

    assert predictions == ["P1"] * 10


def test_all_p2_observations():

    parent1 = ["G"] * 10
    parent2 = ["T"] * 10

    observations = ["T"] * 10

    predictions, _, _, _ = viterbi_decode(
        parent1,
        parent2,
        observations,
        switch_probability=0.02
    )

    assert predictions == ["P2"] * 10


def test_parental_switch():

    parent1 = ["G"] * 10
    parent2 = ["T"] * 10

    observations = ["G"] * 5 + ["T"] * 5

    predictions, _, _, _ = viterbi_decode(
        parent1,
        parent2,
        observations,
        switch_probability=0.02
    )

    expected = ["P1"] * 5 + ["P2"] * 5

    assert predictions == expected


def test_missing_observations():

    parent1 = ["G"] * 7
    parent2 = ["T"] * 7

    observations = ["G", "G", ".", ".", ".", "G", "G"]

    predictions, _, _, _ = viterbi_decode(
        parent1,
        parent2,
        observations,
        switch_probability=0.02
    )

    assert predictions == ["P1"] * 7


def test_single_marker():

    parent1 = ["G"]
    parent2 = ["T"]

    observations = ["T"]

    predictions, _, dp, predecessor = viterbi_decode(
        parent1,
        parent2,
        observations,
        switch_probability=0.02
    )

    assert predictions == ["P2"]

    assert dp.shape == (1, 2)

    assert predecessor.shape == (1, 2)

    assert (predecessor == -1).all()


def test_tie_breaking():

    parent1 = ["G"]
    parent2 = ["T"]

    observations = ["."]

    predictions, _, dp, _ = viterbi_decode(
        parent1,
        parent2,
        observations,
        switch_probability=0.02
    )

    assert dp[0, 0] == dp[0, 1]

    assert predictions == ["P1"]#tie-breaking rule(if each of node equal, choose the first one)



def test_empty_sequence():

    '''
    If the code inside produces the error we expect, the test passes. 
    If it does not produce an error, the test fails.
    '''
    with pytest.raises(ValueError):

        viterbi_decode(
            [],
            [],
            [],
            switch_probability=0.02
        )


def test_unequal_sequence_lengths():

    with pytest.raises(ValueError):

        viterbi_decode(
            ["G", "G"],
            ["T"],
            ["G", "T"],
            switch_probability=0.02
        )


def test_invalid_switch_probability():

    with pytest.raises(ValueError):

        viterbi_decode(
            ["G","G"],
            ["T","G"],
            ["G","G"],
            switch_probability=-0.1
        )