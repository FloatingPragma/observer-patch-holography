"""Determine the enrolled turn with four P readings and six H bits."""

from collections import defaultdict
from dataclasses import replace
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "check.py"))
N, U = T["N"], T["U"]
# The calibration uses only the eight public openings. No input label at run time.
KEYS = {
    "X+": ("111101 110100", "1120 0111"),
    "X-": ("100010", "1101 0101"),
    "Y+": ("010001", "1100 0100"),
    "Y-": ("111110 111000", "1121 0112"),
    "Z++": ("000000", "1000 0000"),
    "Z+-": ("111111 111100", "1020 0022"),
    "Z-+": ("010101 010100", "1111 0012"),
    "Z--": ("101010 101000", "1110 0011"),
}
BILLS = {
    name: tuple((v[2 * i] - 1 + 3 * (v[2 * i + 1] - 1)) % 8 for i in range(1, 5))
    for name, v in N["preparations"](N["load"]("poles")[0])
    if name in KEYS
}
ZERO = (0, 0, 0, 0)


def identify(key, i):
    (name,) = (name for name, both in KEYS.items() if key in both[i].split())
    return name


def bills(name, role):
    ph = BILLS[name]
    return sum(
        (
            U["spend"]((ph[T["NEXT"][i]] - ph[i]) % 8)
            for i in range(role * 2, role * 2 + 2)
        ),
        (),
    )


def first(name):
    if name in ("X+", "Z-+"):
        return (1, 0, 0, 0)
    if name == "X-":
        return (0, 0, 0, 2)
    return ZERO


def digits(entries):
    return "".join(map(str, entries))


def hcode(c, d):
    return digits(t[j] for j in (0, 2, 4) for t in (c, d))


def pcode(a, b, s, t):
    return digits((a[2], b[6], s, t))


def response(side, phase, events):
    """H side after the first 64 exchanges. Element zero answers group 64."""
    step = T["cycle"]
    state = (0, 0, 0, 0)
    for _ in range(64 + phase):
        state, _ = step(state, side, 1)
    out = []
    for k in range(64, 96):
        a, b, x, y = state
        for t, m, n in events:
            if t == k:
                a += m
                b += n
        state, bit = step((a, b, x, y), side, 1)
        out.append(bit)
    return tuple(out), state


def proof():
    trials = []
    for lab in N["load"]("poles")[:2]:
        side = lab["side"]
        chart = next(
            r for r in N["load"]("arms" + str(lab["level"])) if r["side"] == side
        )
        for name, ph in BILLS.items():
            a, b, c, d = T["C"]["part"](chart, lab["rows"][name + "0000"])
            assert identify(hcode(c, d), 0) == name
            advance = first(name)
            assert all(x <= y for x, y in zip(advance, bills(name, 1), strict=True))
            total = 0
            for i in (0, 1):
                m, n = advance[2 * i : 2 * i + 2]
                possibilities = set()
                for dates in combinations_with_replacement(range(64, 86), m + n):
                    events = [(t, int(j < m), int(j >= m)) for j, t in enumerate(dates)]
                    word, state = response(side, ph[2 + i], events)
                    assert state == response(side, (ph[2 + i] + m + 3 * n) % 8, [])[1]
                    possibilities.add(word[22])
                (bit,) = possibilities
                total += bit
            assert identify(pcode(a, b, c[18] + d[18], total), 1) == name
            sums = tuple(x + y for x, y in zip(c, d, strict=True))
            trials.append((name, a[:63] + b[:63] + sums[:63], total))
        # At 86 no subset of an optimal payment separates X- from Y+.
        possibilities = set()
        for name in ("X-", "Y+"):
            allowed = bills(name, 1)
            for split in product(*(range(j + 1) for j in allowed)):
                r = [
                    response(side, k, [(86, *split[2 * i : 2 * i + 2])])[0]
                    for i, k in enumerate(BILLS[name][2:])
                ]
                possibilities.add(T["C"]["add"](*r)[:23])
        assert len(possibilities) == 1
    assert len(trials) == 16
    for i, j in combinations(range(189), 2):
        table = defaultdict(set)
        for name, v, last in trials:
            table[v[i], v[j], last].add(name)
        assert max(map(len, table.values())) > 1
    print("Both orientations, all signal deliveries 64–85, all 17,766 earlier pairs")


def native():
    A = run_path(str(N["ARMS"] / "acquire.py"))
    digest = sha256()
    count = 0
    for panel in N["load"]("poles"):
        for rev in (False, True):
            a, ids = A["setup"](panel["level"], panel["side"], rev, False)
            slots = [N["slots"](a, ids, i) for i in range(2)]
            for name, stock in N["preparations"](panel):
                if name not in KEYS:
                    continue
                starts = a.stock.copy()
                starts[ids] = stock
                for mode in (
                    ["last"]
                    + ["split"] * (name == "X-")
                    + ["late"] * (name in {"X-", "Y+"})
                ):
                    bank = A["Settlement"](replace(a, stock=starts))
                    cut = 0

                    def until(j):
                        nonlocal cut
                        bank.advance(limit=2 * (j - cut))
                        cut = j
                        for i in (0, 1):
                            assert bank.words(ids[i]).tolist().count(slots[i][0]) == j

                    def give(dose):
                        nonlocal bank
                        if any(dose):
                            plan = dict(zip(ids[2:], dose, strict=True))
                            bank = A["reserve"](bank, plan)
                            A["advance_reserved"](bank, plan, limit=0)

                    def read(i, j):
                        u = ids[i]
                        return U["read"](
                            i,
                            slots[i],
                            bank.words(u),
                            bank.front[i, : bank.credit[u]],
                            j,
                        )

                    until(64)
                    h = identify(hcode(*read(1, 7)[0]), 0)
                    signal = first(h)
                    if mode == "split":
                        give(ZERO + (0, 0, 0, 1))
                        until(85)
                        give(ZERO + (0, 0, 0, 1))
                    else:
                        until(86 if mode == "late" else 85)
                        give(ZERO + signal)
                    until(87)
                    (x, y), dates = read(0, 87)
                    key = pcode(
                        x, y, dates[20] - dates[19] - 1, dates[87] - dates[86] - 1
                    )
                    p = identify(key, 1)
                    assert h == name and p == ("Y+" if mode == "late" else name)
                    until(96)
                    balance = tuple(
                        v - q for v, q in zip(bills(h, 1), signal, strict=True)
                    )
                    give(bills(p, 0) + balance)
                    bank.advance()
                    assert bank.settled and not bank.remaining
                    arms = tuple(tuple(t) for i in (0, 1) for t in read(i, 160)[0])
                    match = [
                        arms[i][111:154] == arms[j][15:58]
                        for i, j in enumerate(T["NEXT"])
                    ]
                    yes = p == h
                    assert match == [yes, yes, True, True]
                    count += 1
                    row = [
                        panel["level"],
                        panel["side"],
                        rev,
                        name,
                        mode,
                        key,
                        h,
                        p,
                        [bank.words(u).tobytes().hex() for u in ids],
                        [
                            bank.front[i, : bank.credit[u]].tolist()
                            for i, u in enumerate(ids[:2])
                        ],
                    ]
                    digest.update(
                        json.dumps(row, separators=(",", ":")).encode() + b"\n"
                    )
    assert count == 88
    assert (
        digest.hexdigest()
        == "a85beb085b99b33141aab0642ea9e36f94b25e68be3da975b0b4fc1f3b37e5d7"
    )
    print(count, digest.hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions, optionally use --native.")
    proof()
    if sys.argv[1:]:
        native()
