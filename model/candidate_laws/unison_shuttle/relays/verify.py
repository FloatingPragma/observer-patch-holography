"""Compare fresh receiver extracts with the sealed tables, field by field."""

from pathlib import Path
import sys

import numpy as np

from . import exit, odds, read, ring


def table(path):
    with np.load(path, allow_pickle=False) as arc:
        return dict(arc)


def check_exits(expected, actual):
    assert set(expected) == set(actual) == set(exit.KEYS)
    for name in exit.KEYS:
        if name in ("y", "kick", "gradient", "next", "past", "close"):
            # Independent sparse and dense solves and pairwise sums.
            tol = 1e-9 if name == "gradient" else 1e-12
            np.testing.assert_allclose(actual[name], expected[name], rtol=0, atol=tol)
            np.testing.assert_array_equal(
                np.sign(actual[name]), np.sign(expected[name])
            )
        else:
            np.testing.assert_array_equal(actual[name], expected[name])
    first, second = exit.score(expected), exit.score(actual)
    for name, groups in first.items():
        for group, summary in groups.items():
            other = second[name][group]
            for key in ("motion", "order", "n", "meters"):
                assert summary[key] == other[key]
            if summary["meter_z"] is None:
                assert other["meter_z"] is None
            else:
                np.testing.assert_allclose(
                    summary["meter_z"], other["meter_z"], rtol=0, atol=1e-10
                )
    return float(np.max(np.abs(actual["gradient"] - expected["gradient"])))


def run(main, edges, loops, moves):
    for folder in (main, loops):
        np.testing.assert_array_equal(
            np.load(folder / "faces.npy", allow_pickle=False),
            np.load(read.HERE / "faces.npy", allow_pickle=False),
        )
    for seed in read.SEEDS:
        name = seed + ".npz"
        _, response = read.load(seed)
        _, corners = ring.load(seed)
        outlets = odds.load(seed)
        for path in (main / name, edges / name):
            assert read.digest(table(path)) == read.digest(response)
        for path in (main / (seed + "-ring.npz"), loops / name):
            assert ring.digest(table(path)) == ring.digest(corners)
        err = max(
            check_exits(outlets, table(path))
            for path in (main / (seed + "-exit.npz"), moves / name)
        )
        print(seed, len(response["t"]), len(corners["t"]), len(outlets["t"]), err)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
