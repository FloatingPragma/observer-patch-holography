"""One common autonomous fit of U's anonymous job readings and the saved work."""

from cmath import exp
from math import pi, sqrt, sin, cos
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "exterior_change.py"))
# Spectra in units of pi times the action unit divided by T.
LADDER = tuple(j / 2 for j in range(8))
ALIAS = tuple(x + 4 * int(j in (1, 4, 5, 6)) for j, x in enumerate(LADDER))
RINGS = (((0, 4), "10"), ((2, 6), "10"), ((1, 3, 5, 7), "1100"))


def orbit(levels, step):
    return tuple(
        exp(-2j * pi * levels.index(i) * step / len(levels)) / sqrt(len(levels))
        if i in levels
        else 0j
        for i in range(8)
    )


def overlap(a, b):
    return sum(x.conjugate() * y for x, y in zip(a, b, strict=True))


def evolve(state, spectrum, t):
    return tuple(
        z * exp(-1j * pi * energy * t)
        for z, energy in zip(state, spectrum, strict=True)
    )


def mean(state, spectrum):
    return sum(abs(z) ** 2 * x for z, x in zip(state, spectrum, strict=True))


def observe(state, yes):
    return sum(abs(overlap(v, state)) ** 2 for v in yes)


def operator():
    states = {}
    yes = []
    for group, (levels, pattern) in enumerate(RINGS):
        for i, b in enumerate(pattern):
            state = orbit(levels, i)
            if b == "1":
                yes.append(state)
            prefix = (pattern * 4)[i : i + 4]
            states[int(group > 0), prefix] = state
    assert len(states) == 8 and len(yes) == 4
    for i, v in states.items():
        for j, w in states.items():
            assert abs(overlap(v, w) - int(i == j)) < 1e-12
    return states, yes


def predict(states, yes, occupied, first, spectrum=LADDER):
    state = states.get((occupied, first))
    if state is None:
        return None
    expected = (1 if spectrum == LADDER else 3) + occupied
    assert abs(mean(state, spectrum) - expected) < 1e-12
    obs = []
    for k in range(8):
        result = observe(evolve(state, spectrum, k / 2), yes)
        assert abs(result - round(result)) < 1e-12
        obs.append(str(round(result)))
    assert "".join(obs[:4]) == first
    return "".join(obs[4:])


def seven():
    """A higher-energy fit to the observed recurring words away from the midpoint."""
    spectrum = (2, 7, 0, 2, 4, 6, 8)
    a = (1 / sqrt(2), 1 / sqrt(2), 0, 0, 0, 0, 0)
    basis = [
        (0, 0) + tuple(exp(-4j * pi * n * j / 5) / sqrt(5) for n in range(5))
        for j in range(5)
    ]
    yes = (a, basis[0], basis[2], basis[4])

    def quiet(sign):
        return tuple(
            cos(pi / 12) * x + sign * sin(pi / 12) * y
            for x, y in zip(basis[0], basis[2], strict=True)
        )

    for v, w, bill in (
        (a, "1100", 4.5),
        (evolve(a, spectrum, 1), "0011", 4.5),
        (quiet(1), "1010", 3.5),
        (quiet(-1), "1010", 4.5),
        (evolve(quiet(-1), spectrum, 0.4), "0101", 4.5),
    ):
        assert abs(mean(v, spectrum) - bill) < 1e-12
        for k, digit in enumerate(w * 3):
            t = k // 2 + 0.4 * (k % 2)
            assert abs(observe(evolve(v, spectrum, t), yes) - int(digit)) < 1e-12


def check():
    states, yes = operator()
    for occ, w in states:
        assert predict(states, yes, occ, w) == predict(states, yes, occ, w, ALIAS) == w
    slow = states[1, "1100"]
    for spectrum, sign in ((LADDER, 1), (ALIAS, -1)):
        q = observe(evolve(slow, spectrum, 0.25), yes)
        assert abs(q - (2 + sign * sqrt(2)) / 4) < 1e-12
        print("Quarter-interval prediction", q)
    seven()
    runs = E["load"]()
    answers = E["compare"](runs)
    for key, first in answers.items():
        level, rev, pr, case, setting, occupied = key
        if setting != "base":
            continue
        pred = predict(states, yes, occupied, first)
        actual = E["word"](level, pr, runs[key])[12:16]
        assert (actual == pred) == (level == 202 or not occupied or case == 3)
    ref = E["paths"](202, 0, runs[202, False, 0, 1, "base", 1])
    records = E["forecasts"](E["load"](True), ref)
    for (_, _, occ), (result, grid, match, seq) in records.items():
        first = seq[:4]
        prediction = predict(states, yes, occ, first)
        assert prediction == predict(states, yes, occ, first, ALIAS)
        assert result == (
            "outside"
            if prediction is None
            else "hit"
            if prediction == seq[4:]
            else "miss"
        )
    print(
        "Verified midpoint fit, alias, alternate clock and",
        len(records),
        "held comparisons",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions.")
    check()
