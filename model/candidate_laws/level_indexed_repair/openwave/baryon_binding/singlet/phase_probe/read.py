"""Decode paid thresholds and reconstruct projected amplitudes without using the acquisition model."""

import argparse
from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3] / "experiments/particle_identification"
OLD = PI / "joint/target_sign/transport/interference"
PRIOR = runpy.run_path(str(OLD / "read.py"))
U, P, N, R, D, W, M = (PRIOR[k] for k in ("U", "P", "N", "R", "D", "W", "M"))
PROGRAMS = {
    "one8": (8,),
    "one11": (11,),
    "plus": (14, 21, 22, 28, 32, 33),
    "minus": (11, 14, 19, 23, 27, 29),
    "smallPlus": (11, 12, 17, 22, 30, 32),
    "smallMinus": (11, 13, 20, 27, 29, 33),
}
TRAINS = ("plus", "minus", "smallPlus", "smallMinus")


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def mul(a, b):
    vals = [x * y for x in a for y in b]
    return min(vals), max(vals)


def div(a, b):
    assert b[0] > 0
    return mul(a, (1 / b[1], 1 / b[0]))


def scale(n, a):
    return mul((F(n), F(n)), a)


def trig(steps):
    real, imag, r = PRIOR["moment"](4, steps)
    return (real - r, real + r), (-imag - r, -imag + r)


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def display(a):
    # Outward integer rounding at 0.0001; results stay JSON numbers.
    return [float((a[0] * 10000 // 1) / 10000), float(-((-a[1] * 10000) // 1) / 10000)]


def flag(words, roster):
    local, paid = PRIOR["read_books"](words, roster)
    issued = Counter()
    for (u, v, _), n in paid.items():
        issued[u, v] += n
    assert issued == Counter((u, v) for u in (R, M) for v in roster[str(u)][0])
    issuers = [v for kind, v, _ in local[W] if kind == "in"]
    assert issuers in ([R, M], [M, R])
    return issuers == [R, M]


def power(tape, roster, dark):
    lo, hi = 0, 5000
    it = iter(tape)
    while lo < hi:
        k = (lo + hi) // 2
        if flag(next(it), roster):
            lo = k + 1
        else:
            hi = k
    result = (max(F(0), F(2 * lo - 1, 200)), F(2 * lo + 1, 200))
    assert lo < 5000, "The upper power threshold must resolve the response"
    if dark:
        assert not flag(next(it), roster)
        result = (F(0), F(1, 10**8))
    assert next(it, None) is None
    return result


def exposed(row, roster, x, program, slot, blocked, sig, ref):
    _, prime = PRIOR["read_books"](row["prime"], roster)
    assert prime == {(P, U, 2): 1, (P, N, 2): 1}
    payer = []
    finance = []
    assert len(row["slots"]) == 34
    for tick, words in enumerate(row["slots"], 1):
        local, paid = PRIOR["read_books"](words, roster)
        (receipt,) = local[R]
        assert receipt[0] == "in"
        selected = (
            P
            if tick == slot and sig and not blocked
            else W
            if tick in PROGRAMS[program] and ref
            else D
        )
        assert receipt[1] == selected
        payer.append((tick, selected))
        if tick in PROGRAMS[program] and ref:
            whole = Counter({v: n for (u, v, _), n in paid.items() if u == W})
            assert whole == Counter(roster[str(W)][0])
        if any(u == U and v == P for u, v, _ in paid):
            finance.append(tick)
    assert finance == ([] if blocked else [{-1: 1, 0: 4, 1: 7}[x]])
    dark = not sig and not ref
    observed = [power(bits, roster, dark) for bits in row["reports"]]
    active = [p for p in payer if p[1] in (P, W)]
    for independent, reading in enumerate(observed):
        n = F(len(active))
        forecast = (n, n)
        for (a, i), (b, j) in combinations(active, 2):
            if not independent or i == j:
                c, _ = trig(b - a)
                forecast = add(forecast, scale(2, c))
        assert overlaps(forecast, reading), (program, slot, reading, display(forecast))
    return observed


def signed(powers):
    return sub(add(powers["11"], powers["00"]), add(powers["10"], powers["01"]))


def check():
    raw = load(HERE / "books.json.gz")
    extra = load(HERE / "conjugate-books.json.gz")
    for priority, panel in raw.items():
        other = extra[priority]
        assert other["roster"] == panel["roster"]
        assert set(other["cases"]).isdisjoint(panel["cases"])
        panel["cases"].update(other["cases"])
    prefixes = load(OLD.parent / "books.json.gz")
    prior = load(PI / "joint/recurring_charge/books.json.gz")
    rows = {}
    reports = 0
    for key, panel in sorted(raw.items()):
        pr = int(key)
        roster = panel["roster"]
        q, offsets = PRIOR["meter"](roster, prior["support"], prior["reporters"])
        zero, _ = PRIOR["target"](prefixes[f"{pr}/live/0"], roster, q, offsets)
        for x in (-1, 0, 1):
            outer, stock = PRIOR["target"](
                prefixes[f"{pr}/live/{x}"], roster, q, offsets
            )
            delta = {
                v: PRIOR["signed"](outer[v] - zero[v])
                for v in outer
                if outer[v] != zero[v]
            }
            assert (
                delta == ({U: x} if x else {}) and stock[P] == 1 and stock[U] == 3 + x
            )
        for case, row in panel["cases"].items():
            x, pg, slot, blocked, cuts = case.split("/")
            x, slot, blocked = int(x), int(slot), int(blocked)
            measured = exposed(row, roster, x, pg, slot, blocked, *map(int, cuts))
            if pr == 0:
                rows[case] = measured
            else:
                assert rows[case] == measured
            reports += sum(map(len, row["reports"]))

        def receiver_word(case):
            return tuple(w[str(R)] for w in panel["cases"][case]["slots"])

        for train in TRAINS:
            for slot in (7, 9, 10):
                for cuts in ("00", "01", "10", "11"):
                    assert (
                        len(
                            {
                                receiver_word(f"{x}/{train}/{slot}/0/{cuts}")
                                for x in (-1, 0, 1)
                            }
                        )
                        == 1
                    )
            assert receiver_word(f"0/{train}/7/1/11") == receiver_word(
                f"0/{train}/7/0/01"
            )
    assert len(rows) == 168 and len(raw) == 2

    def cards(x, pg, slot, blocked, mode):
        return {
            s: rows[f"{x}/{pg}/{slot}/{blocked}/{s}"][mode]
            for s in ("00", "01", "10", "11")
        }

    response = {}
    for p in TRAINS:
        for slot in (7, 9, 10):
            for mode in (0, 1):
                common = cards(0, p, slot, 0, mode)
                assert all(cards(x, p, slot, 0, mode) == common for x in (-1, 1))
            assert all(
                cards(0, p, slot, 0, 0)[s] == cards(0, p, slot, 0, 1)[s]
                for s in ("00", "10", "01")
            )
        off = cards(0, p, 7, 1, 0)
        assert off["10"][0] == 0 and off["11"] == off["01"]
        at = {s: signed(cards(0, p, s, 0, 0)) for s in (7, 9, 10)}
        split = {s: signed(cards(0, p, s, 0, 1)) for s in (7, 9, 10)}
        assert all(a >= F("-.016") and b <= F(".016") for a, b in split.values())
        # |b|<=0.0001 from the dark threshold and |b+t|² in [0.995,1.005].
        # Therefore 0.994 < |t|² < 1.006 by the two triangle inequalities.
        assert cards(0, p, 7, 0, 0)["10"] == (F(".995"), F("1.005"))
        norm = F(".994"), F("1.006")
        xval = div(at[7], scale(2, norm))
        c3, s3 = trig(3)
        yval = div(sub(div(at[10], scale(2, norm)), mul(c3, xval)), s3)
        c2, s2 = trig(2)
        gain = div(s2, s3)
        predicted = add(mul(sub(c2, mul(gain, c3)), at[7]), mul(gain, at[10]))
        assert overlaps(predicted, at[9]) and not overlaps(predicted, split[9])
        response[p] = {
            "referencePower": display(cards(0, p, 7, 0, 0)["01"]),
            "bothAt7": display(cards(0, p, 7, 0, 0)["11"]),
            "independentAt7": display(cards(0, p, 7, 0, 1)["11"]),
            "realRatio": display(xval),
            "imagRatio": display(yval),
            "fourShutterAt7": display(at[7]),
            "predictedAt9": display(predicted),
            "observedAt9": display(at[9]),
            "observedAt10": display(at[10]),
            "splitContrastAt9": display(split[9]),
            "blockedPair": display(off["11"]),
        }
    assert (
        response["plus"]["realRatio"][0] > 1.59
        and response["minus"]["realRatio"][1] < -1.59
    )
    assert (
        0.55
        < response["smallPlus"]["realRatio"][0]
        <= response["smallPlus"]["realRatio"][1]
        < 0.68
    )
    assert (
        -0.68
        < response["smallMinus"]["realRatio"][0]
        <= response["smallMinus"]["realRatio"][1]
        < -0.55
    )
    controls = {}
    for pg in ("one8", "one11"):
        a = cards(0, pg, 7, 0, 0)
        assert a["01"] == a["10"] == (F(".995"), F("1.005"))
        observed = signed(a)
        expected = scale(2, trig(PROGRAMS[pg][0] - 7)[0])
        assert overlaps(observed, expected)
        controls[pg] = display(observed)
    return {
        "exposures": len(rows) * 2,
        "paidThresholdReports": reports,
        "closingCreditAtR": 34,
        "remoteLeadChecks": controls,
        "axes": response,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = check()
    raw = json.dumps(result, indent=2, sort_keys=True) + "\n"
    p = HERE / "readings.json"
    if args.record:
        p.write_text(raw)
    assert p.read_text() == raw
    print(result)
