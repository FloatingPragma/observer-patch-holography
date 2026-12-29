"""Replay both ends of each payment, then ask what L can distinguish."""

from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = (
    HERE.parents[5]
    / "experiments/particle_identification/photon/charged_target/converted_pair"
)
OLD = run_path(str(OPT / "opened_x_read.py"))
load, peers, priced, slot, D, X, B, T, N = (
    OLD[k] for k in ("load", "peers", "PRICED", "SLOT", "D", "X", "B", "T", "N")
)
L, R, U, PILOT = 32676876, 32676866, 32676874, 32670739
STATIONS = dict(D=D, X=X, B=B)
assert peers(D) == (B, N, X) and peers(X) == (L, D, R) and peers(B) == (T, D, U)
assert slot(PILOT, L) == 3 and slot(X, L) == 5


def hits(raw):
    bits = []
    waiting = 0
    for ticket in bytes.fromhex(raw):
        if ticket == 3:
            bits.append(waiting)
            waiting = 0
        else:
            assert ticket == 5 and not waiting
            waiting = 1
    assert waiting == 0
    return tuple(bits)


def exposure(arm, row, active, dose, drive, length):
    assert row.keys() == {"setup", "words", "final"}
    opening = priced(arm["opening"], active)
    opening.update(priced({str(PILOT): arm["pilot"]}, [PILOT]))
    count = {u: n for u, (n, _) in opening.items()}
    hand = {u: k for u, (_, k) in opening.items()}
    heard = set(opening).union(*(peers(u) for u in opening))
    assert count[PILOT] == 1 and set(peers(PILOT)).isdisjoint(active)
    words = {u: bytearray() for u in heard}

    def issue(u):
        assert count[u] >= 2
        count[u] -= 1
        k = hand[u]
        v = peers(u)[k]
        words[u].append(k)
        words[v].append(slot(u, v))
        hand[u] = (k + 1) % 3
        if v in count:
            count[v] += 1

    def give(letters):
        for letter in letters:
            count[STATIONS[letter]] += 1
        while max(count[u] for u in active) > 1:
            for u in active:
                while count[u] > 1:
                    issue(u)

    give(dose)
    assert row["setup"] == {str(u): w.hex() for u, w in words.items()}
    for w in words.values():
        w.clear()
    for _ in range(length):
        give(drive)
        count[PILOT] += 3
        for _ in range(3):
            issue(PILOT)
    assert row["words"] == {str(u): w.hex() for u, w in words.items()}
    assert len(hits(row["words"][str(L)])) == length
    assert priced(row["final"], active) == {u: (count[u], hand[u]) for u in active}
    assert (count[PILOT], hand[PILOT]) == opening[PILOT]


def cycle(arm, active, m):
    # On a resident opening a single surplus moves until it reaches an outlet.
    def one(s, u):
        hand = dict(zip(active, s, strict=True))
        while u in hand:
            v = peers(u)[hand[u]]
            hand[u] = (hand[u] + 1) % 3
            u = v
        return tuple(hand.values()), u

    opening = priced(arm["opening"], active)
    start = tuple(opening[u][1] for u in active)
    assert all(n == 1 for n, k in opening.values())
    states = []
    exits = []
    s = start
    while s not in states:
        states.append(s)
        s, v = one(s, X)
        exits.append(v)
    assert len(states) == m and s == start
    word = tuple(int(v == L) for v in exits)
    dated = {word[k:] + word[:k]: k for k in range(m)}
    assert len(dated) == m
    shifts = {}
    for u in active:
        changes = {(states.index(one(s, u)[0]) - i) % m for i, s in enumerate(states)}
        assert len(changes) == 1
        shifts[u] = changes.pop()
    assert shifts == ({X: 1, D: 3} if m == 8 else {X: 1, D: 3, B: 8})
    for source, total in totals(arm).items():
        for s in states:
            p = s
            counts = Counter()
            for _ in range(m):
                p, v = one(p, STATIONS[source])
                counts[v] += 1
            assert p == s and counts == Counter(total)
    for dose, row in arm["probes"].items():
        observed = hits(row["words"][str(L)])
        assert observed[:m] == observed[m:]
        assert dated[observed[:m]] == sum(shifts[STATIONS[k]] for k in dose) % m
    assert [i for i in range(m) if 2 * i % m == 1] == ([] if m == 8 else [11])
    if m == 21:
        for start in states:

            def batch(letters):
                s = start
                seen = Counter()
                for letter in letters:
                    s, v = one(s, STATIONS[letter])
                    seen[v] += 1
                return s, seen

            target, base = batch("X")
            for half in ("DB", "BBBB"):
                mid, _ = batch(half)
                assert states.index(mid) == (states.index(start) + 11) % 21
                final, paid = batch(half * 2)
                copies = 1 if half == "DB" else 3
                assert final == target and paid == base + Counter(
                    {N: 1, T: copies, U: copies}
                )
    return word


def totals(arm):
    out = {}
    for source, row in arm["cycles"].items():
        assert row["final"] == arm["opening"]
        words = row["words"]
        allowed = [L, R, N, B] if len(arm["opening"]) == 2 else [L, R, N, T, U]
        out[source] = {
            v: sum(hits(words[str(v)])) if v == L else len(bytes.fromhex(words[str(v)]))
            for v in allowed
        }
    return out


def assay(data):
    old = load(OPT / "opened_x.json.gz")
    standards = OLD["calibrate"](old["settings"])
    OLD["flights"](old["flights"], standards)
    trials = ("flight", "last", "blank", "direct", "preset")
    assert data.keys() == {f"{sense}/{case}" for sense in (-1, 1) for case in trials}
    for case in trials:
        assert data[f"1/{case}"] == data[f"-1/{case}"]
    enrolled = data["1/flight"]
    assert enrolled == data["1/last"]
    for key, result in data.items():
        sense, case = key.split("/")
        arrives = case in ("flight", "last")
        assert (result["xcredit"], result["xbook"]) == (
            (1, "05") if arrives else (0, "")
        )
        for label, active, m in (("held", (D, X), 8), ("released", (D, X, B), 21)):
            arm = result[label]
            if case in ("flight", "last", "blank"):
                prior = old["flights"][f"{sense}/{case}/{X}"]["clear"]
                assert arm["opening"] == {str(u): prior[str(u)] for u in active}
            if case == "preset":
                assert arm == enrolled[label]
            if case == "direct":
                assert arm["opening"][str(X)] == enrolled[label]["opening"][str(X)]
            doses = {"", "X", "D", "DD"}
            if m == 21:
                doses.update(["B", "DB", "BB", "BBBB", "DBDB", "B" * 8, "BDDB"])
            assert arm["probes"].keys() == doses
            assert set(arm["cycles"]) == set("DX" if m == 8 else "DXB")
            for dose, row in arm["probes"].items():
                exposure(arm, row, active, dose, "X", 2 * m)
            for drive, row in arm["cycles"].items():
                exposure(arm, row, active, "", drive, m)
            if case == "blank":
                assert priced(arm["opening"], active)[X][0] == 0
                continue
            word = cycle(arm, active, m)
            expected = totals(enrolled[label])
            assert totals(arm) == expected
            if m == 8:
                slots = [i + 1 for i, b in enumerate(word) if b]
                assert slots == ([1, 3, 6] if case == "direct" else [1, 4, 7])
            else:
                probes = arm["probes"]
                original = probes["X"]
                for source, copies in (("DBDB", 1), ("BDDB", 1), ("B" * 8, 3)):
                    imitation = probes[source]
                    for field in ("words", "final"):
                        assert imitation[field] == original[field]
                    for v, delta in ((L, 0), (R, 0), (N, 1), (T, copies), (U, copies)):
                        assert (
                            len(payee(imitation, v)) - len(payee(original, v)) == delta
                        )
                        if delta == 0:
                            assert payee(imitation, v) == payee(original, v)
                    assert payee(original, L) == b"\x05" and not payee(original, T)
    return totals(enrolled["held"]), totals(enrolled["released"]), standards


def payee(row, v):
    return bytes.fromhex(row["setup"][str(v)])


def calibrate(held, opened, standards):
    assert held == {
        "D": dict(zip([L, R, N, B], [1, 1, 3, 3])),
        "X": dict(zip([L, R, N, B], [3, 3, 1, 1])),
    }
    assert opened == {
        k: dict(zip([L, R, N, T, U], values))
        for k, values in (
            ("D", [3, 3, 9, 3, 3]),
            ("X", [8, 8, 3, 1, 1]),
            ("B", [1, 1, 3, 8, 8]),
        )
    }
    reference = F(held["X"][L], 8)
    one = (21 * reference - opened["X"][L]) / opened["X"][T]
    assert one == F(-1, 8)

    def gain(g, n):
        return {
            k: (row[L] + g * row[T] + n * row[N]) / F(21) for k, row in opened.items()
        }

    raw = gain(0, 0)
    signed = gain(one, 0)
    rival = gain(F(1, 16), F(-1, 16))
    for row in (raw, rival):
        assert row["X"] == 2 * (row["B"] + row["D"])
    assert raw["X"] == 8 * raw["B"] and raw["D"] == 3 * raw["B"]
    assert signed == {"D": F(1, 8), "X": reference, "B": 0}
    assert rival == signed | {"B": F(1, 16)}
    assert all(-8 * q == standards[STATIONS[k]] for k, q in signed.items())
    assert standards[L] + standards[R] == -8 and standards[T] == 1 and standards[N] == 0
    print("Full-cycle gains from X alone, in order X,D,B:", *[signed[k] for k in "XDB"])
    print("Second calibration at X and D, same order:", *[rival[k] for k in "XDB"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    calibrate(*assay(load(HERE / "books.json.gz")))
    run_path(str(HERE / "bridge.py"))["verify"]()
    run_path(str(HERE / "doors.py"))["verify"]()
    replay = json.loads((HERE / "replay.json").read_text())
    assert replay["id"] == "catch-halves" and replay["rows"] == ["OW-01", "OW-12"]
    assert [[v["value"] for v in frame["values"]] for frame in replay["frames"]] == [
        ["1, 4, 7", "1, 3, 6", "1, 4, 7"],
        ["1 and 3", "3 and 8", "1"],
        ["0", "0", "1", "3"],
        ["3/8", "1/8", "0", "1/16"],
        ["0", "3", "3", "1"],
        ["4/32", "32/32", "4/4", "27"],
    ]
    print("200 assays, 8 and 21 dated positions, all recurring starts verified.")
