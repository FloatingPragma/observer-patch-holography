"""Independently replay the matched work, marginals and two-observer entropy contrast."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
SOURCE, LAUNCHER = 0, 7


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def contrast(phases, late, early):
    n = len(phases)
    assert n == len(set(phases)) == len(late) == len(early)
    assert Counter(late) == Counter(early)
    deterministic = Counter(zip(phases, late, strict=True))
    fair = deterministic + Counter(zip(phases, early, strict=True))
    # Compare frequency tables with a common denominator of 2n.
    control = deterministic + deterministic
    for index in (0, 1):

        def marginal(joint):
            vector = Counter()
            for pair, count in joint.items():
                vector[pair[index]] += count
            return vector

        assert marginal(fair) == marginal(control)
    # Splitting one phase of weight 1/n in half increases entropy by ln(2)/n.
    m = sum(a != b for a, b in zip(early, late, strict=True))
    assert Counter(fair.values()) == +Counter({1: 2 * m, 2: n - m})
    assert Counter(control.values()) == Counter({2: n})
    return Fraction(m, n)


def check(key, panel, held):
    sites = panel["sites"]
    assert sites == [0, 7, 33, 65] and len(held) == panel["period"] == 6
    zero = dict.fromkeys(sites, 0)
    state = OLD["State"](
        dict(zip(sites, panel["hands"], strict=True)),
        dict.fromkeys(sites, 1),
        zero,
        zero,
    )
    phases, late, early = [], [], []
    for i, pair in enumerate(held):
        p = state.debit[SOURCE] % 9
        phases.append(p)
        signatures = []
        for arm, sequence in (
            ("late", (LAUNCHER, SOURCE)),
            ("early", (SOURCE, LAUNCHER)),
        ):
            shots = pair[arm]
            assert tuple(x["payer"] for x in shots) == sequence
            after = state
            counts = Counter()
            for shot in shots:
                assert shot["loss"] == shot["units"] == 1
                after, route = OLD["discharge"](panel, after, shot)
                assert (
                    route
                    and panel["doors"][str(route[-1][0])][route[-1][1]] == panel["sink"]
                )
                counts.update(route)
                if shot["payer"] == LAUNCHER:
                    actual = bytes.fromhex(shot["words"][str(LAUNCHER)])
                    assert actual and actual[0] < 3
                    (early if arm == "early" else late).append(actual)
            signatures.append((after, counts))
        # Each directed outlet count, even to the common collector, matches.
        assert signatures[0] == signatures[1]
        assert signatures[0][0].stock == dict.fromkeys(sites, 1)
        assert pair["early"][0] == panel["sequence"][i]
        assert pair["early"][1] == panel["cases"][i]["one"]["probes"]["7"]
        assert pair["late"][0] == panel["cases"][i]["blank"]["probes"]["7"]
        state, _ = OLD["discharge"](panel, state, panel["sequence"][i])
    assert state.debit[0] % 9 == phases[0]
    seed = int(key.split("/")[0])
    assert phases == {1477: [0, 1, 3, 4, 5, 8], 2026: [0, 1, 2, 3, 7, 8]}[seed]
    full = contrast(phases, late, early)
    door = contrast(phases, [w[0] for w in late], [w[0] for w in early])
    assert full == {1477: Fraction(2, 3), 2026: Fraction(1, 2)}[seed]
    assert door == Fraction(1, 2)
    print(
        f"{key}: joint H increase in bits: whole fresh book {full}, first paid door {door}; both marginals fixed."
    )
    return (phases, late, early)


def main():
    old, held = load(HERE.parent / "books.json.gz"), load(HERE / "books.json.gz")
    assert set(held) == set(old) == {"1477/0", "1477/1", "2026/0", "2026/1"}
    results = {key: check(key, old[key], value) for key, value in held.items()}
    for seed in (1477, 2026):
        assert results[f"{seed}/0"] == results[f"{seed}/1"]
    print(
        "48 matched two-grant exposures checked; total work, working stocks and final doors match phase by phase."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
