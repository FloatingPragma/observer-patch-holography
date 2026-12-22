from math import log

import numpy as np
import pytest

from . import free, score


def test_free_clocks_reproduce_all_choices_and_ties():
    data = score.records()
    assert len(data) == 2048
    assert sum(row[3] for row in data) == 4916
    assert sum(row[4] for row in data) == 1665
    assert all(not any(n for n, _ in words) for mark, words, *_ in data if not mark)
    assert sum(mark and not any(n for n, _ in words) for mark, words, *_ in data) == 12
    expected = [
        (120, 20914, 20408, [0]),
        (121, 17058, 16492, [-1, 1]),
        (116, 25290, 24209, [2]),
        (135, 19054, 18017, [3, 4]),
    ]
    for j, (marks, n, k, allowed) in enumerate(expected):
        rows = data[j::4]
        assert sum(row[0] for row in rows) == marks
        result = score.predict([row[1] for row in rows])
        assert (result["answers"], result["hits"]) == (n, k)
        assert j in allowed and result["choices"] == allowed
        assert (result["gain"][4 + j] > log(400)) == (j == 3)
        assert result["gaps"][4 + j] == 0


def test_fresh_delivery_and_clock_word_guards():
    data = score.records()
    for trial in range(3):
        # A marked interval with no eligible questions, one with answers and a miss.
        assert free.release((0, trial)) == data[4 * trial]
    words = data[4][1]
    total, ready = score.counts([words])
    np.testing.assert_array_equal(
        ready,
        [int.from_bytes(bytes.fromhex(word), "big").bit_count() for _, word in words],
    )
    assert total.sum() == 83
    with pytest.raises(ValueError, match="Missing address"):
        score.counts([words[1:]])
    with pytest.raises(ValueError, match="Incomplete clock word"):
        score.counts([words[:-1] + [[2, "01"]]])
    with pytest.raises(ValueError, match="Bad exposure"):
        score.counts([[[1, "80"]] + words[1:]])
    with pytest.raises(ValueError, match="Bad exposure"):
        score.counts([data[0][1]])
