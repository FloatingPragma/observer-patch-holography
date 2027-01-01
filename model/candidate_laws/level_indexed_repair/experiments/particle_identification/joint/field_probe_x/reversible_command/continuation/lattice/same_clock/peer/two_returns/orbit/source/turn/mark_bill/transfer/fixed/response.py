"""Do the conditional and open-loop commands restore the specified readings?"""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().with_name("read.py")))
MODES = R["MODES"]
prices = R["prices"]


def audit(lab):
    p, h, d, s, x, f, y = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    wheel = R["W"]["wheel"](chart, p, f, y, 2)

    def position(b, c, t):
        i = R["phase"](wheel, b, c, t)
        assert i is not None
        return i

    early = Counter()
    starts = Counter()
    out = Counter()
    reversed_pairs = {}
    census = defaultdict(list)
    paired = defaultdict(list)
    odd = {}
    last = {}
    after = Counter()
    one, changed = 0, 0
    for g, k in R["INPUTS"]:
        data = {mode: lab["runs"][f"{g}{k}{mode}"] for mode in MODES}
        raw = {mode: R["read"](lab, trial) for mode, trial in data.items()}
        ref = raw["idle"]
        for mode, (b, c, labels, marks) in raw.items():
            assert all(
                (b[i], c[i], marks[i]) == (ref[0][i], ref[1][i], ref[3][i])
                for i in range(1, 49)
            )
            assert c[49] == ref[1][49] and marks[49] == ref[3][49]
            paired[mode].append((c[48], c[56]))
            for t in (48, 49, 56, 64):
                census[mode, t].append((b[t], c[t]))
            assert prices(data[mode], 48) == prices(data["idle"], 48)
            i = position(b, c, 48)
            assert position(b, c, 64) == i
            if mode != "idle":
                assert prices(data[mode], 64) == tuple(
                    a - 1 for a in prices(data["idle"], 64)
                )
                assert marks[64] == ref[3][64] + 1
            if mode == "idle":
                assert position(b, c, 56) == i
            if mode == "odd":
                u = position(b, c, 56)
                assert u == (i + 1) % 8
                odd[g, k] = (b, c, labels, marks)
                pattern = tuple(b[n] for n in range(45, 49))
                result = tuple(b[n] for n in range(53, 57))
                assert last.setdefault(pattern, {}).setdefault(i, result) == result
            if mode != "flip":
                continue
            state = {q: (position(b, c, q), labels[q]) for q in (32, 40, 48, 56, 64)}
            early[state[32]] += 1
            starts[state[48]] += 1
            out[state[56]] += 1
            assert state[40] == state[56] and state[48] == state[64]
            for q in (32, 40, 48, 56):
                a, label = state[q]
                target, code = state[q + 8]
                (r,) = (j for j in range(4) if not wheel[(a + 2 * j) % 8][0])
                assert code == (r or 4 - label)
                assert target == (a + 2 * code) % 8 and b[q + 8] != b[q]
                assert data[mode]["grants"][str(q)] == [3 - code, code - 1]
                if q >= 40:
                    assert (
                        reversed_pairs.setdefault(state[q], state[q + 8])
                        == state[q + 8]
                    )
            one += b[49] != b[48]
            changed += b[49] != ref[0][49]
            after[
                tuple(
                    v - a
                    for v, a in zip(
                        prices(data[mode], 56), prices(data["idle"], 56), strict=True
                    )
                )
            ] += 1
    assert len(early) == 24 and len(starts) == len(out) == len(reversed_pairs) == 12
    assert all(reversed_pairs[z] == v for v, z in reversed_pairs.items())
    for v, n in starts.items():
        z = reversed_pairs[v]
        assert n == (3 if wheel[v[0]][0] else 1)
        assert out[v] == starts[z] and n * out[v] == 3
    assert len(last) == 4 and all(
        len(rows) == len(set(rows.values())) == 2 for rows in last.values()
    )
    freq = {key: R["frequencies"](pairs) for key, pairs in census.items()}
    expected = (0, 6, 6, 12) if p == 662994 else (3, 3, 3, 15)
    a, b0, c0, e = expected
    for mode in MODES:
        assert freq[mode, 48] == freq[mode, 64] == expected
        assert freq[mode, 56] == (
            (3 * a, 3 * b0, c0 // 3, e // 3) if mode == "flip" else expected
        )
    assert one == changed == 6 and freq["flip", 49] == (0, 0, 6, 18)
    measured = {m: R["frequencies"](v) for m, v in paired.items()}
    assert measured["idle"] == measured["together"] == (6, 0, 0, 18)
    assert measured["odd"] == (3, 3, 3, 15)
    assert measured["flip"] == ((0, 6, 2, 16) if p == 662994 else (0, 6, 10, 8))

    def c_answer(z):
        return int(not wheel[(z[0] - 2) % 8][1])

    assert Counter(map(c_answer, starts)) == (
        {0: 2, 1: 10} if p == 662994 else {0: 4, 1: 8}
    )
    reconstructed = [
        (c_answer(z), c_answer(reversed_pairs[z])) for z in starts.elements()
    ]
    assert Counter(reconstructed) == Counter(paired["flip"])
    print(
        p,
        "joint",
        expected,
        freq["flip", 56],
        "paired",
        measured["flip"],
        "price differences",
        after,
    )
    if p == 1728332:
        # Retrospective equal mixtures. Verify the whole four-payment reference,
        # final C, label and both bills before opening the alternative question.
        common = (5, 1)
        references = []
        for alt in ((2, 1), (3, 3)):
            panel = [alt, common]

            def report(z):
                b, c, labels, m = odd[z]
                key = "".join(map(str, z))
                run = lab["runs"][key + "odd"]
                return (
                    tuple(b[j] for j in range(45, 49)),
                    c[48],
                    labels[48],
                    prices(run, 48),
                )

            references.append(list(map(report, panel)))
            assert [(odd[z][0][48], odd[z][1][48]) for z in panel] == [(1, 1), (0, 0)]
            assert [odd[z][0][56] for z in panel] == [int(alt == (2, 1)), 1]
            assert [(odd[z][0][64], odd[z][1][64]) for z in panel] == [(1, 1), (0, 0)]
            assert all(reading[2] == 1 for reading in references[-1])
        assert references[0] == references[1]
        assert [odd[z][3][48] for z in ((2, 1), (3, 3))] == [35, 36]
        assert [prices(lab["runs"][z + "odd"], 56) for z in ("21", "33")] == [
            (86, 99),
            (87, 99),
        ]
        # The controller chooses the identical pair of doses on all three.
        answers = {}
        for key in ("21", "33", "51"):
            run = lab["runs"][key + "flip"]
            assert (run["grants"]["48"], run["grants"]["56"]) == ([0, 2], [2, 0])
            b, c, _, _ = R["read"](lab, run)
            answers[key] = (b[56], c[56])
        assert answers == {"21": (0, 1), "33": (0, 0), "51": (1, 1)}
        pair = [lab["runs"][z + "idle"] for z in ("21", "33")]
        parts = [bytes.fromhex(r["words"][str(p)]).split(bytes(range(3))) for r in pair]
        assert parts[0][28:65] == parts[1][28:65] and parts[0][27] != parts[1][27]
        assert [prices(r, 56) for r in pair] == [(87, 99)] * 2
    return reversed_pairs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for lab in R["archive"]():
        audit(lab)
