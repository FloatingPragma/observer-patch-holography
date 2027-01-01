"""Read P and H's books and test the four- and five-sign predictions."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

ARMS = (
    Path(__file__).resolve().parents[2]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command"
    / "continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms"
)
C = run_path(str(ARMS / "check.py"))
ODD = ("X+", "Y-", "X-", "Y+")
EVEN = tuple("Z" + z + p for z, p in product("+-", repeat=2))
STARTS = ODD + EVEN
CELLS = tuple(product("+-", repeat=2))
FLIP = {"+": "-", "-": "+"}
WORDS = tuple(s for s in map("".join, product("01", repeat=4)) if s.count("1") % 2)


def agreement(a, b):
    return "+" if a == b else "-"


def cell(word):
    a, c, b, _ = word
    return agreement(a, c), agreement(c, b)


def decode(word):
    """Opening from an initial quartet and H's later C sign."""
    a, c, b, d, v = word
    if word[:4] in WORDS:
        return "X" + agreement(a, c) if d == v else "Y" + agreement(c, b)
    return "Z" + agreement(a, b) + agreement(a, v)


def reports(lab, row, name, period):
    # Each buyer counts its own groups. H's final scored group 60 closes before its triple 61.
    (_, (a, b)), (_, (c, d)) = (
        C["buyer"](lab, row, u, 4 * period + 61) for u in (0, 1)
    )
    rows = {}
    for k in range(5):
        start = k * period
        first = C["readout"]((a, b, c, d), start)
        law = Counter()
        for i, word in enumerate(first):
            j = start + 15 + 5 * i
            report = word + C["sign"](c, j + 6)
            law[report] += 1
            if k == 0:
                assert decode(report) == name
                # A full second quartet at lag four or five can leave a tie.
                if name in ("X+", "Y+") and word == "0001":
                    more = (a, c, b, d)
                    assert "".join(C["sign"](s, j + 4) for s in more) == "1110"
        assert law.total() == 8
        rows[name, k] = law
        if k == 0 and name in ("X+", "Y+"):
            assert any(x == y == "0001" for x, y in zip(first, first[1:]))
    return rows


def quartet(rows):
    laws = {}
    for key, row in rows.items():
        counts = Counter()
        for word, n in row.items():
            counts[word[:4]] += n
        laws[key] = counts
    return laws


def check_odd(rows):
    # Real amplitudes are in units of 1/sqrt(2). The four squared
    # coordinates give the cell weights. Split each between complements.
    states = {}
    for name in ODD:
        axis, s = name
        v = {}
        for ab in CELLS:
            i = int(axis == "Y")
            v[ab] = int(ab[i] == s) * (1 if ab[1 - i] == "+" else -1)
        assert sum(v.values()) == 0 and sum(t * t for t in v.values()) == 2
        states[name] = v
        for k in range(5):
            assert rows[name, k] == Counter({w: 2 * v[cell(w)] ** 2 for w in WORDS})
            v = {(b, FLIP[a]): t for (a, b), t in v.items()}
    for k in range(5):
        assert rows["X+", k] + rows["X-", k] == rows["Y+", k] + rows["Y-", k]
    # Off-diagonal matrix element on (++,+-), scaled by four.
    for axis, target in (("X", -1), ("Y", 0)):
        assert (
            sum(states[axis + s]["+", "+"] * states[axis + s]["+", "-"] for s in "+-")
            == target
        )
    support = {name: {cell(w) for w in rows[name, 0]} for name in ODD}
    assert sum(map(len, support.values())) == 8
    assert (
        max(
            n * len(set.intersection(*(support[t] for t in subset)))
            for n in range(1, 5)
            for subset in combinations(ODD, n)
        )
        == 2
    )


def check_four(fixed, feedback, local):
    assert feedback == local
    check_odd(fixed)
    for name in ODD:
        assert all(fixed[name, k] == feedback[name, k] for k in range(5))
    for name in EVEN:
        _, z, p = name
        initial = Counter(
            {
                w: 2
                for w in map("".join, product("01", repeat=4))
                if w not in WORDS and agreement(w[0], w[2]) == z
            }
        )
        for k in range(5):
            assert feedback[name, k] == initial
            if k % 2 == 0:
                assert fixed[name, k] == initial
            else:
                phase = p if k == 1 else FLIP[p]
                assert fixed[name, k] == Counter(
                    {
                        w: 4
                        for w in WORDS
                        if agreement(w[0], w[2]) == z and agreement(w[0], w[1]) == phase
                    }
                )


def check_five(rows, extra):
    # Lower bound. At most one more use of the same channel separates
    # each pair among the selected histories, including mixed inputs.
    histories = [(name, 0) for name in STARTS] + extra
    for (a, j), (b, k) in combinations(histories, 2):
        assert any(rows[a, j + t].keys().isdisjoint(rows[b, k + t]) for t in (0, 1))
    # Upper bound. Give each distinct law one label and check that
    # the next label is a well-defined permutation on the measured menu.
    label = {i: tuple(sorted(r.items())) for i, r in rows.items()}
    assert len(set(label.values())) == len(histories)
    turn = {}
    for name, k in product(STARTS, range(4)):
        src, dst = label[name, k], label[name, k + 1]
        assert turn.setdefault(src, dst) == dst
    assert set(turn) == set(turn.values()) == set(label.values())


def compare(lab, fixed_runs, decisions, local_runs):
    assert fixed_runs["ids"] == lab["ids"]
    controls = fixed_runs["rows"]
    fixed, feedback, local = {}, {}, {}
    for name in STARTS:
        fixed.update(reports(lab, controls[name + "1111"], name, 64))
        chosen = decisions[name]
        if chosen == "1111":
            feedback.update({(name, k): fixed[name, k] for k in range(5)})
        else:
            feedback.update(reports(lab, controls[name + chosen], name, 64))
        for k, cmd in enumerate(chosen):
            same = sum(n for w, n in feedback[name, k].items() if w[1] == w[3])
            assert same in (0, 4, 8) and cmd == ("1" if same == 4 else "0")
        local.update(reports(lab, local_runs[name], name, 96))
        assert local[name, 0] == fixed[name, 0] == feedback[name, 0]
    check_four(quartet(fixed), quartet(feedback), quartet(local))
    check_five(fixed, [(name, 1) for name in EVEN])
    check_five(feedback, [])
    check_five(local, list(product(("X+", "X-"), (1, 2))))
    for policy, expected in ((feedback, 0), (local, 8)):
        row = policy["X+", 1]
        assert sum(n for w, n in row.items() if w[3] == w[4]) == expected
        assert all(sum(n for w, n in row.items() if w[i] == "1") == 4 for i in (3, 4))
    return fixed, feedback, local


def early(charts, poles, turns):
    """H reads the first five local groups, without knowing the orientation."""
    samples = {}
    for key, lab in charts.items():
        for name in STARTS:
            rows = [
                row
                for opening, row in poles[key]["rows"].items()
                if opening.startswith(name)
            ] + [turns[key]["rows"][name]]
            assert len(rows) > 1

            def first_five(row):
                _, (c, d) = C["buyer"](lab, row, 1, 6)
                return "".join(
                    str(x) for pair in zip(c[:5], d[:5], strict=True) for x in pair
                )

            (word,) = {first_five(row) for row in rows}
            assert set(word) <= {"0", "1"}
            assert samples.setdefault((name, key[1]), word) == word

    def reads(positions):
        seen = {}
        for (name, _), word in samples.items():
            value = "".join(word[i] for i in positions)
            if seen.setdefault(value, name) != name:
                return False
        return True

    choice = (0, 1, 4, 5, 8, 9)
    assert reads(choice)
    assert not reads(range(8))
    assert not any(reads(c) for c in combinations(range(10), 5))
    assert [
        tuple("".join(samples[n, s][j] for j in choice) for s in (1, 2)) for n in STARTS
    ] == [
        ("111101", "110100"),
        ("111110", "111000"),
        ("100010", "100010"),
        ("010001", "010001"),
        ("000000", "000000"),
        ("111111", "111100"),
        ("010101", "010100"),
        ("101010", "101000"),
    ]
    print("All eight openings from H alone: groups 1, 3, 5, both orientations")


def main():
    def panels(name):
        return {(p["level"], p["side"]): p for p in C["load"](name)}

    poles, probes, turns = map(panels, ("poles", "probe", "local"))
    charts = {
        (r["level"], r["side"]): r
        for level in (2, 202)
        for r in C["load"]("arms" + str(level))
        if r["bias"] and not r["priority_reversed"]
    }
    assert charts.keys() == poles.keys() == probes.keys() == turns.keys()
    assert set(charts) == set(product((2, 202), (1, 2)))
    early(charts, poles, turns)
    reference = None
    for key, lab in charts.items():
        result = compare(lab, poles[key], probes[key]["feedback"], turns[key]["rows"])
        if reference is None:
            reference = result
        assert result == reference
        print(key, "eight openings, three operations, five counts verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
