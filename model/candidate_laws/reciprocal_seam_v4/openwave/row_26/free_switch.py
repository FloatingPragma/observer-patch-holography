"""A duration generator on the nine singlets and exact held sine controls."""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

from flint import fmpz_mat
import numpy as np

from . import nested_screen as n

OUT = Path(__file__).with_suffix(".json")
# Gaussian integer numerator arrays. Sweeps on the right come first.
ONE, ZERO = n.EYE, n.EYE * 0


def adjoint_turn(swap):
    return (ONE, -swap)


def bracket(a, b):
    """i[a,b] with the same implicit scale as ab."""
    u, v = n.multiply(a, b)
    x, y = n.multiply(b, a)
    return y - v, u - x


def observables():
    """Pulled-back swaps, omitting powers of two that only scale rows."""
    forward = reverse = (ONE, ZERO)
    active = {}
    for j, edge in enumerate(n.VISITS):
        x = n.swap(edge)
        active[edge] = n.multiply(reverse, n.multiply((x, ZERO), forward)), j
        forward = n.multiply((ONE, x), forward)
        reverse = n.multiply(reverse, adjoint_turn(x))
    r, i = n.multiply(reverse, forward)
    assert np.array_equal(r, 256 * ONE) and not np.any(i)
    # GH=GI and BF=AB in stationary mean, by the unchanged outer comparison.
    observed = {edge: a for edge, a in active.items() if edge not in ("GI", "AB")}
    for (edge, (a, j)), (other, (b, k)) in combinations(active.items(), 2):
        comm = bracket(a, b)
        if np.any(comm):
            observed[f"{edge},{other}"] = comm, j + k
    assert len(observed) == 17
    for i, j, k in n.REGIONS:
        observed[i + j + k] = (n.swap(i + j) + n.swap(i + k) + n.swap(j + k), ZERO), 0
    for edge in n.VISITS[:4]:
        a, j = active[edge]
        later = n.multiply(reverse, n.multiply(a, forward))
        observed["DG,next_" + edge] = bracket(active["DG"][0], later), j + 8
    return observed


def traces(rows):
    """Signed traces against the first 21 sine directions. No diagonalization."""
    a = np.array(
        [np.concatenate((y.T, x.T)).ravel() for (x, y), _ in rows.values()],
        dtype=object,
    )
    current = ONE.astype(object), ZERO.astype(object)
    f = tuple(x.astype(object) for x in n.sweep())
    powers = []
    for _ in range(21):
        current = n.multiply(current, f)
        assert current[1].trace() == 0
        powers.append(np.concatenate(current).ravel())
    return a @ np.array(powers).T


def report():
    spec = json.loads(n.OUT.read_bytes())
    assert spec["manifest_sha256"] == n.reg.DIGEST
    rows = observables()
    h = traces(rows)
    first = fmpz_mat(h[:19, :19].tolist())
    later = fmpz_mat(h[:17].tolist() + h[19:].tolist())
    assert first.rank() == 19 and later.rank() == 21
    inverse = first.inv()
    tests = {}
    for i, name in enumerate(n.REGIONS, 17):
        column = [inverse[k, i] for k in range(19)]
        nums = [
            Fraction(int(x.p), int(x.q)) * 16 ** (k + 1) for k, x in enumerate(column)
        ]
        norm = sum(map(abs, nums))
        weights = [x / norm for x in nums]
        scaled = [x / (42 * 16 ** (k + 1)) for k, x in enumerate(weights)]
        answer = (h[:, :19] @ scaled).tolist()
        slopes = {
            label: value / (2**d)
            for (label, (_, d)), value in zip(rows.items(), answer, strict=True)
        }
        assert all(
            (v != 0) == (key == name or "next" in key) for key, v in slopes.items()
        )
        tests[name] = dict(
            sine_coefficients=weights,
            nonzero_traces={k: v for k, v in slopes.items() if v},
            terminal_equal_sum_high_minus_low=slopes[name] / 32,
        )
    return dict(
        release=spec["release"],
        manifest_sha256=spec["manifest_sha256"],
        holders=spec["holders"],
        sweep=n.VISITS,
        active_and_commutators=list(rows)[:17],
        rank_with_two_triples=first.rank(),
        rank_with_four_delayed=later.rank(),
        trials=tests,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), default=str, indent=2) + "\n")
