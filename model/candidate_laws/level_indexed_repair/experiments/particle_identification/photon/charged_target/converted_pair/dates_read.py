"""Verify both dates at M, the charge contrast and the price at each receipt."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "drive_read.py"))
load, peers = R["load"], R["peers"]
A, N, T, B, D, Y, Z, V, C, M, W = (
    R[k] for k in ("A", "N", "T", "B", "D", "Y", "Z", "V", "C", "M", "W")
)
BASE = load(HERE / "drive.json.gz")


def trace(turn, case, mode, setting, db):
    key = f"{turn}/{case}"
    books, prices, reported, pages = db["trials"][f"{key}/{mode}/{setting}"]
    path = R["route"](BASE, turn, case)
    det = R["Detector"](path, mode)
    det.h[W] = peers(W).index(N)
    assert det.stock(W) == 0 and W not in R["Q"]
    det.s[W] = 1  # The one W grant fills its vacancy without enabling work.
    expected = det.run({A: 3, N: 4})
    assert expected == {
        u: bytes(x % 8 for x in bytes.fromhex(raw)).hex() for u, raw in books.items()
    }
    on = int(setting not in ("no-source", "plain"))
    raw = db["flights"][f"{key}/{on}"]
    assert bytes.fromhex(raw) == bytes(
        x + 8 * on for x in bytes.fromhex(BASE["flights"][key])
    )
    mask = Counter()
    if setting != "plain":
        mask.update(
            {
                Y: 2,
                A: int(setting in ("early-Y", "both")),
                N: 8 * int(setting in ("early-Z", "both")),
                W: 8 * int(setting != "no-W"),
                C: 16 * int(setting != "no-C"),
                V: 16 * int(setting != "no-V"),
            }
        )
    credit = Counter()
    page = defaultdict(lambda: [None, None])

    def receive(v, sender, copies):
        credit[v] += 1
        new = sender | mask[v]
        for j, bits in enumerate((3, 9)):
            if new != mask[v] and new == bits:
                assert page[v][j] is None
                page[v][j] = [v, credit[v]]
            if not page[v][j]:
                page[v][j] = copies[j]
        mask[v] = new

    for v in path[1:]:
        receive(v, on, [None, None])
    queues = {int(u): deque(bytes.fromhex(s)) for u, s in books.items()}
    messages = defaultdict(deque)
    snapshots = {u: [mask[u]] for u in (Y, Z)}
    reached = False
    while any(queues.values()):
        change = False
        for u, q in queues.items():
            if not q:
                continue
            bits, k = divmod(q[0], 8)
            if k < 3:
                assert mask[u] == bits
                v = peers(u)[k]
                if R["working"](v):
                    messages[u, v].append((bits, page[u].copy()))
            else:
                v = det.priority(u)[k - 3]
                if not messages[v, u]:
                    continue
                sent, copies = messages[v, u].popleft()
                assert bits == sent
                receive(u, bits, copies)
                if u in snapshots and credit[u] <= 2:
                    snapshots[u].append(mask[u])
                if u == M and credit[u] == 2:
                    assert reported == page[u]
                    reached = True
            q.popleft()
            change = True
        assert change
    assert reached and not any(messages.values())
    assert pages == {str(u): page[u] for u in (V, C, M, Y, Z)}
    for u, v in ((Y, V), (Z, C)):
        assert len(snapshots[u]) == 3
        for t, (bits, attempts) in enumerate(
            zip(snapshots[u], prices[str(u)], strict=True)
        ):
            assert [a[0] for a in attempts] == [[2], [1], [0, 1]][t]
            for j, (_, sent, got) in enumerate(attempts):
                k = (peers(u).index(v) + j) % 3
                assert sent == 8 * bits + k and got == 8 * bits + 3 + det.priority(
                    peers(u)[k]
                ).index(u)
    return books, reported


def phase_checks():
    # Charges are counted in thirds. The first phase repeats after two
    # thirds, the second after three, so six residues exhaust the pair.
    def phase(k):
        return (F(k, 2) % 1, F(k, 3) % 1)

    assert {phase(2 * k)[0] for k in range(6)} == {0}
    assert [k for k in range(6) if phase(k) == (F(1, 2), 0)] == [3]
    assert [k for k in range(-8, 9) if phase(k) == (F(1, 2), 0)] == [-3, 3]
    assert phase(1)[0] == phase(3)[0] and phase(1)[1] != phase(3)[1]
    assert phase(9) == phase(3)
    assert phase(-2)[0] != phase(1)[0] and phase(-2)[1] == phase(1)[1]
    # A legal countermodel to equal increments at a unit-valued output.
    assert phase(1 + 2) == phase(3) and phase(-1 - 2) == phase(-3)


def main():
    db = load(HERE / "dates.json.gz")
    assert (len(db["flights"]), len(db["trials"])) == (10, 48)
    for turn in (1, -1):
        for mode in ("V-first", "C-first"):
            compact = set()
            expected = {
                "late": (2, 2),
                "early-Y": (1, 2),
                "early-Z": (2, 1),
                "both": (1, 1),
            }
            for setting, (left, right) in expected.items():
                books, pages = trace(turn, "flight", mode, setting, db)
                compact.add(books[str(M)])
                assert pages == [[Y, left], [Z, right]]
            assert len(compact) == 1
            for setting in ("no-V", "no-C", "no-source", "no-W", "plain"):
                books, pages = trace(turn, "flight", mode, setting, db)
                if setting == "no-V":
                    assert pages == [[M if mode == "V-first" else V, 1], [Z, 2]]
                elif setting == "no-C":
                    assert pages == [[Y, 2], [C if mode == "V-first" else M, 1]]
                elif setting == "no-W":
                    assert pages == [[Y, 2], None]
                else:
                    assert pages == [None, None]
                if setting == "plain":
                    old = BASE["trials"][f"{turn}/flight/{mode}/3/5"]["books"]
                    for u, donor in ((Y, A), (Z, N)):
                        words = bytes.fromhex(books[str(u)])
                        assert len(words) == 3 and words[0] == words[1] == 3 + R[
                            "inbound"
                        ](u).index(donor)
                        assert words[2] < 3 and books[str(u)] == old[str(u)]
                    assert books[str(M)] == old[str(M)]
            for case in ("last", "miss", "blank"):
                books, pages = trace(turn, case, mode, "late", db)
                assert pages == ([[Y, 2], [Z, 2]] if case == "last" else [None, None])
    phase_checks()
    print(
        "48 exposures. Both first or second dates recovered together at M at fixed prices."
    )
    print(
        "Two equal integer-thirds increments give zero at 3/2 exposure. Either unit gives half a turn."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
