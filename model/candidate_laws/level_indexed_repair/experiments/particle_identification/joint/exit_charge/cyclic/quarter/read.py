"""Verify the independent phase reports, held frequencies and all binary response words."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
S = runpy.run_path(str(HERE / "selection.py"))
CYCLIC = S["CYCLIC"]


def diagnostics(p):
    a = sum(p, Fraction()) / 4
    b, c = (p[0] - p[2]) / 2, (p[1] - p[3]) / 2
    balanced = p[0] + p[2] == p[1] + p[3]
    return balanced, b * b + c * c <= min(a, 1 - a) ** 2


def check_transfer(reference):
    data = CYCLIC["load"](HERE / "held.json.gz")
    old, new, codes = S["transfer_pair"]()
    assert set(S["calibration"]()[2]).isdisjoint(new)
    ring, rim, roster = [data[k] for k in ("ring", "rim", "roster")]
    assert not {str(u) for u in data["park"]}.intersection(roster)

    def one(frame):
        out, inc = CYCLIC["observe"](frame, roster, ring, rim)
        assert sum(out) == 1 and not any(inc)
        return out.index(1)

    measured = []
    assert len(data["groups"]) == len(data["enrollment"]) == 2
    for r, h, code in zip(old, new, codes, strict=True):
        name = "".join(map(str, h))
        assert (
            tuple(tuple(map(one, shots)) for shots in data["enrollment"][name]) == code
        )
        drive, trials = data["groups"][name]
        fired = Counter(one(shot) for q in drive for shot in q)
        assert [fired[i] for i in range(6)] == [2, 1, 1, 2, 1, 1]
        assert len(trials) == 5 and all(t["blank"] == {} for t in trials)
        bits = tuple(int(one(t["science"]) == 1) for t in trials)
        assert bits == (*reference[r], reference[r][0])
        measured.append(bits)
    rates = tuple(Fraction(sum(x), 2) for x in zip(*measured, strict=True))
    assert rates == (1, Fraction(1, 2), 0, Fraction(1, 2), 1)
    print(
        "Independently enrolled held openings:",
        new,
        "; frequencies:",
        *(str(p) for p in rates),
    )


def main():
    archive, exits, orbits, signatures = S["calibration"]()
    pair = S["held_pair"]()
    data = CYCLIC["load"](HERE / "books.json.gz")
    ring, rim, roster, parks = (data[k] for k in ("ring", "rim", "roster", "park"))
    assert (ring, rim) == (archive["ring"], archive["rim"])
    assert len(set(parks)) == 9 and all(str(u) not in roster for u in parks)
    assert set(data["groups"]) == {"".join(map(str, h)) for h in orbits}

    def one(frame):
        outgoing, returning = CYCLIC["observe"](frame, roster, ring, rim)
        assert sum(outgoing) == 1 and not any(returning)
        return outgoing.index(1)

    catalogue = {}
    calibrated = defaultdict(set)
    for h, cycle in orbits.items():
        turns, trials = data["groups"]["".join(map(str, h))]
        assert len(turns) == 4 and len(trials) == 5
        counts = Counter()
        bits = []
        for n, (k, trial) in enumerate(zip(cycle, trials, strict=True)):
            assert not trial["blank"]
            assert sum(counts.values()) + len(parks[: 8 - 2 * n]) + 1 == 9
            science = one(trial["science"])
            assert science == exits[k, 1]
            bits.append(int(science == 1))
            if h in pair:
                signature = tuple(map(one, trial["cal"]))
                assert signature == signatures[h][n]
                calibrated[signature].add(n % 4)
            else:
                assert "cal" not in trial
            if n < 4:
                hands = k
                for shot in turns[n]:
                    counts[one(shot)] += 1
                    hands = CYCLIC["advance_hands"](hands, shot, ring)
                assert hands == cycle[n + 1]
        assert tuple(counts[i] for i in range(6)) == (2, 1, 1, 2, 1, 1)
        assert bits[0] == bits[4]
        catalogue[h] = tuple(bits[:4])
    assert len(calibrated) == 6 and all(len(v) == 1 for v in calibrated.values())
    words = Counter(catalogue.values())
    passing, proper = 0, 0
    for w, count in words.items():
        balanced, bounded = diagnostics(tuple(map(Fraction, w)))
        passing += count * balanced
        proper += count * (balanced and bounded)
        assert (balanced and bounded) == (len(set(w)) == 1)
    held = tuple(
        Fraction(catalogue[pair[0]][n] + catalogue[pair[1]][n], 2) for n in range(4)
    )
    assert held[:3] == (1, Fraction(1, 2), 0)
    assert held[3] == 0 and len(words) == 13 and (passing, proper) == (176, 36)
    print(
        "Registered openings:",
        pair,
        "; individual responses:",
        *[catalogue[h] for h in pair],
    )
    print("Equal mixture:", *(str(p) for p in held), "; repeated fourth step:", held[0])
    print(
        "320 openings;",
        passing,
        "pass opposite sums;",
        proper,
        "admit a bounded single harmonic.",
    )
    print("Distinct four-bit response words:", len(words), sorted(words.items()))
    print(
        "Independent five-source signatures report all four quarter settings on the selected pair."
    )
    target = (2, 1, 0, 1)
    engineered = next(
        (
            hs
            for hs in combinations(sorted(catalogue), 2)
            if tuple(map(sum, zip(*(catalogue[h] for h in hs), strict=True))) == target
        ),
        None,
    )
    print("Full-census equal-mixture control:", engineered)
    check_transfer(catalogue)
    return catalogue, held, engineered


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the independent replay.")
    main()
