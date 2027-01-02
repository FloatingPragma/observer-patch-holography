"""Eager local replies using the native service and archived V,P mount.

Run with python3 -IB eager.py, optionally supplying the commands directory.
There are no grants, new archives or changes to the reference service.
"""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path
import sys


def defer_secondary(bank, jobs, secondary, u):
    """Postpone S to U and its descendants, preserving ordinary priorities."""
    early, late = [], []
    payers, receivers = set(), set()
    offset = Counter()
    for q in jobs:
        z = bank.near[q, (int(bank.hand[q]) + offset[q]) % 3]
        offset[q] += 1
        if (q == secondary and z == u) or q in payers or z in receivers:
            payers.add(q)
            if z != bank.a.sink:
                receivers.add(z)
            late.append(q)
        else:
            early.append(q)
    assert late and late[0] == secondary
    return early + late


def trial(st, make, opening, seats, reverse, program, stats, defer):
    bank = make(opening)
    u, c, b, h, v, d, w = seats[:7]
    s = next(i for i in seats if st["name"](opening, i) in (1941, 65171))
    exterior_h = next(i for i in bank.near[h] if i not in (b, v))
    exterior_w = next(i for i in bank.near[w] if i not in (c, d))
    service = st["OLD"]
    decisions = {}

    def issue(q, z):
        return list(bank.near[q]).index(z)

    def receipt(q, z):
        return 3 + list(bank.priority[q]).index(z)

    def book(q):
        return bytes(bank.words(q))

    def pay(jobs):
        if jobs:
            service["mounted"](st["K"], bank, jobs)

    def relay_h():
        pay((h,))
        assert book(h)[-1] == issue(h, v)

    def ordinary():
        bank.advance(limit=1, reverse=reverse)

    def step(k, op):
        caps = {}
        if op in "TJ":
            caps[b] = 2
        if op in "LJG":
            caps[w] = 1
        # Schedule even jobs with room for B's third issue. Deleting
        # one job leaves the remaining local and priority orders intact.
        even = service["permissions"](bank, 0, caps)
        if op == "G":
            first = even.index(b) + 1
            pay(even[:first])
            x, y = st["read_b"](
                book(b), issue(b, c), receipt(b, c), k, int(bank.known[b, 0])
            )
            even = even[first:]
            assert even.count(b) == 1 + x
            if x and not y:
                even.pop(len(even) - 1 - even[::-1].index(b))
            if x and y:
                stats["B third"] += 1
        pay(even)

        odd = service["permissions"](bank, 1, {})
        if defer:
            odd = defer_secondary(bank, odd, s, u)
        pending = False
        b_reply = False
        w_reply = None
        start = 0
        # Run the ordinary list in pieces ending at the potential triggers.
        # Each authorized reply is inserted before the next ordinary job,
        # except when H's own exterior issue still precedes its payment to V.
        for j, q in enumerate(odd):
            if q not in (c, d, h):
                continue
            pay(odd[start : j + 1])
            start = j + 1
            target = bank.near[q, book(q)[-1]]
            # The destination sees this ordinary contact as its own receipt.
            if q == c and target == b and (op in "TJ" or (op == "G" and x == y == 0)):
                assert book(b)[-1] == receipt(b, c) and not b_reply
                pay((b,))
                assert book(b)[-1] == issue(b, h)
                b_reply = True
                stats["B on C"] += 1
                if book(h).count(issue(h, exterior_h)) == k:
                    relay_h()
                else:
                    pending = True
                    stats["H waits on own issue"] += 1
            if q == h and pending:
                assert target == exterior_h
                relay_h()
                pending = False
            if q in (c, d) and target == w and op in "LJG":
                wc, wd = receipt(w, c), receipt(w, d)
                if book(w).count(wc) == book(w).count(wd) == k:
                    assert w_reply is None
                    if op == "G":
                        w_reply = st["read_w"](
                            book(w), wc, wd, k, int(bank.known[w, 1])
                        )
                    else:
                        e = issue(w, exterior_w)
                        assert book(w).count(e) == k
                        w_reply = book(w)[book(w).rindex(e) :].count(wd)
                    if w_reply:
                        stats["W on local receipt"] += 1
                        # U's order is counted for the control, never a condition.
                        if book(u).count(receipt(u, s)) < k:
                            stats["C before S"] += 1
                        pay((w, c))
                        assert book(c)[-1] == issue(c, u)
        pay(odd[start:])
        assert not pending
        if op in "LJG":
            assert w_reply in (0, 1)
        if op == "G":
            assert w_reply == x and b_reply == (x == y == 0)
            decisions[k] = (x, y)

    for _ in range(4):
        ordinary()
    for k, op in enumerate(program, 2):
        ordinary()
        ordinary()
        step(k, op)
    # Read a control on the unaltered registers. These values never
    # enter permissions and are not additional purchases.
    amounts = tuple(int(bank.stock[q]) - 1 for q in seats[:7])
    doors = []
    for q in seats[:7]:
        anchor = next(issue(q, z) for z in seats[:7] if z in bank.near[q])
        doors.append((int(bank.hand[q]) - anchor) % 3)
    for _ in range(19 - 4 * len(program)):
        ordinary()
    return decisions, (amounts, tuple(doors)), [book(q) for q in seats]


def groups(word):
    """Keep the order of issues and the membership of each receipt block."""
    return [
        (r, sorted(g) if r else list(g)) for r, g in groupby(word, lambda z: z >= 3)
    ]


def check(where):
    st = run_path(str(where / "stamps.py"))
    mx = run_path(str(where / "mix.py"))
    old = mx["OLD"]
    main, control = Counter(), Counter()
    for key, idx, make, opening, seats, reverse, runs in st["trials"]():
        opening, seats = st["place"](opening, seats)
        u, c = seats[:2]
        p = opening.bea
        s = next(j for j in seats if st["name"](opening, j) in (1941, 65171))
        priority = list(opening.priority[u])
        start = old["OPENING"][idx]
        for word, (_, books, _) in runs.items():
            ref = list(map(bytes.fromhex, books))
            for defer in [False, True] if word == "G" else [False]:
                stats = control if defer else main
                data, report, logs = trial(
                    st, make, opening, seats, reverse, word, stats, defer
                )
                for k, xy in data.items():
                    assert xy == mx["image"](start, word[: k - 2])
                    stats["G steps"] += 1
                x, y = mx["image"](start, word)
                assert report == (
                    (1 + x, 0, y, 0, 3 - y, 0, 2 - x),
                    (2, x, 2 * y, 2 * y, 0, 1, x),
                )
                assert old["analyze"](logs[0], priority, c, p, s, len(word) + 2) == (
                    1 - x,
                    1 - y,
                )
                assert groups(ref[0]) == groups(logs[0])
                for observed, original in zip(logs, ref, strict=True):
                    assert Counter(observed) == Counter(original)
                assert logs[7:] == ref[7:]
                changed = "".join(
                    r
                    for r, live, prior in zip("UCBHVDW", logs[:7], ref[:7], strict=True)
                    if live != prior
                )
                assert set(changed) <= set("UHV")
                if not defer:
                    assert logs[0] == ref[0], (word, key, idx)
                stats["changed " + (changed or "none")] += 1
                if word == "G" and idx == 1:
                    # Compare H's second exterior issue to B's second receipt.
                    def before(exterior_first, journal):
                        incoming = 3 + list(opening.priority[seats[3]]).index(seats[2])
                        # First two issues in H's local cyclic order use the
                        # interior door B and the exterior door respectively.
                        ext = next(
                            j
                            for j, q in enumerate(opening.near[seats[3]])
                            if q not in (seats[2], seats[4])
                        )
                        pos = [j for j, val in enumerate(journal) if val == ext][1]
                        assert journal[:pos].count(incoming) == (
                            1 if exterior_first else 2
                        )

                    before(True, ref[3])
                    before(False, logs[3])
                if word == "G" and idx in (1, 14):
                    # Credits 6 and 7 in U's own receipt sequence.
                    def pair(journal):
                        return [priority[z - 3] for z in journal if z >= 3][5:7]

                    assert pair(ref[0]) == [s, c]
                    assert pair(logs[0]) == ([c, s] if defer else [s, c])
                stats["arms"] += 1
    assert main == {
        "arms": 576,
        "G steps": 432,
        "B third": 108,
        "B on C": 372,
        "W on local receipt": 336,
        "changed none": 210,
        "changed H": 32,
        "changed V": 258,
        "changed HV": 76,
    }
    assert control == {
        "arms": 24,
        "G steps": 24,
        "B third": 6,
        "B on C": 6,
        "W on local receipt": 12,
        "C before S": 12,
        "changed none": 6,
        "changed U": 6,
        "changed V": 6,
        "changed UH": 2,
        "changed UHV": 4,
    }
    return main, control


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for item in check(
        Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
    ):
        print(item)
