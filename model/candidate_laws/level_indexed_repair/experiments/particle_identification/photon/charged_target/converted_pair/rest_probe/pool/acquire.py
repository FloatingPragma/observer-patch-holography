"""Accumulate actual backward responses on R and price its eighth delivery to O."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
from hashlib import sha256
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
OPEN, LAB, X, R, L, D, P = (BASE[k] for k in ("OPTICS", "LAB", "X", "R", "L", "D", "P"))
O = 32670725  # noqa: E741 (observer O in the original return standard)
H = 32670726
OBS = (X, R, L, D, P, O, H, 32670723)


def physical(bank, ids, u):
    return [int(bank.credit[ids[u]]), int(bank.debit[ids[u]])]


def panel(bank, ids):
    return {u: physical(bank, ids, u) for u in OBS}


def pay(bank, ids, u):
    return LAB["paid"](bank, ids, u)


def do(bank, ids, u, count=1):
    for _ in range(count):
        assert pay(bank, ids, u) is not None


def fund(bank, ids, u, count):
    LAB["admit"](bank, [ids[u]] * count, limit=0)


def delta(cuts, bank, ids):
    return {u: bank.words(ids[u])[sum(cuts[u]) :].tobytes().hex() for u in OBS}


def capture(width, sense, source, guard):
    bank, ids = OPEN["flight"](
        width, sense, source, X, assay=False, x_door=LAB["peers"](X).index(R)
    )
    if guard:
        mesh, mids, starts = OPEN["DRIVE"]["mount"](width, sense, source, "V-first")
        assert mids == ids
        stock = mesh.stock.copy()
        for i in range(mesh.sink):
            if not bank.credit[i] and not bank.debit[i] and i not in (ids[R], ids[H]):
                stock[i] = 0
        quiet = LAB["SP"]["Settlement"](
            replace(mesh, stock=stock, hand=bank.a.hand.copy())
        ).advance()
        fresh = BASE["finish"](quiet, ids, starts)
        assert LAB["book"](bank) == LAB["book"](fresh)
        bank = fresh
    return bank, ids


def run(width, sense, source, *, guard=True, empty=False):
    parked, ids = capture(width, sense, source, guard)
    ref = LAB["book"](parked)
    path = OPEN["DRIVE"]["READ"]["path_of"](
        ref, 1940 if source == "flight" else OPEN["B"]
    )
    prefix = OPEN["EXP"]["RIG"]["serialize"](ref, path)
    if empty:
        stock = parked.stock.copy()
        stock[ids[X]] = 0
        parked = LAB["SP"]["Settlement"](
            replace(parked.a, stock=stock, hand=parked.hand.copy())
        ).advance()
        assert parked.settled and not LAB["book"](parked)
    start_issues = int(parked.debit.sum())
    regions = set(OBS)
    free_books = None
    start = panel(parked, ids)
    row = {}
    endpoint = {}
    for opened in (0, 1, 4, 7):
        bank = LAB["reserve"](parked, [ids[R]] * 21)
        ix = 0
        answered = 0
        for _ in range(21):
            fund(bank, ids, R, 1)
            evt = pay(bank, ids, R)
            assert evt
            if LAB["peers"](R)[evt[0]] == X:
                ix += 1
                if ix <= opened:
                    if pay(bank, ids, X) is not None:
                        answered += 1
        assert ix == 7
        gate = panel(bank, ids)
        got = gate[R][0] - start[R][0]
        assert (got, gate[O][0] - start[O][0]) == (
            (max(0, opened - int(empty)) + 2) // 3,
            7,
        )
        trials = []
        for bid in range(4):
            b = LAB["reserve"](bank, [ids[R]] * bid + [ids[H]] * 2)
            fund(b, ids, R, bid)
            for _ in range(3):
                pay(b, ids, R)
            fund(b, ids, H, 2)
            do(b, ids, H, 2)
            local = delta(gate, b, ids)
            done = physical(b, ids, O)[0] - gate[O][0] == 2
            assert done == (got + bid >= 3)
            row2 = {"bid": bid, "books": local}
            if done and got + bid == 3:
                close = panel(b, ids)
                do(b, ids, X, 7 - int(empty) - answered)
                # Complement the prompt replacement bids only at the end.
                z = LAB["reserve"](b, [ids[R]] * got)
                if got:
                    fund(z, ids, R, got)
                assert not z.remaining
                z.advance()
                free = BASE["archive_delta"](b, z, ids)
                if free_books is None:
                    free_books = free
                assert free_books == free
                regions.update(free)
                assert not z.stock[-1]
                row2.update(
                    deferred=delta(close, b, ids),
                    clearance=[
                        int(z.stock[-1]),
                        int(z.debit.sum()) - start_issues,
                        int(z.credit.sum()) - start_issues,
                    ],
                )
                claim = (z.stock.tobytes(), z.hand.tobytes(), int(z.progress[0]) % 2)
                assert endpoint.setdefault("stock-and-doors", claim) == claim
            trials.append(row2)
        row[opened] = {"launch": delta(start, bank, ids), "trials": trials}
    return dict(
        gates=row,
        start=start,
        free=free_books,
        source=None if empty else source,
        reference=sha256(bytes.fromhex(prefix)).hexdigest(),
        initial={
            u: [int(parked.stock[ids[u]]), int(parked.hand[ids[u]])] for u in regions
        },
        roster={
            u: [
                LAB["peers"](u),
                [
                    2 * parked.a.names[int(j) // 2] + int(j) % 2
                    for j in parked.a.priority[ids[u]]
                    if j >= 0
                ],
            ]
            for u in regions
        },
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")

    def take(width):
        return {
            f"{sense}/{mode}": run(
                width,
                sense,
                "last" if mode == "short" else "flight",
                empty=mode == "dark",
            )
            for sense in (-1, 1)
            for mode in ("optical", "short", "dark")
        }

    data = take(4)
    assert data == take(5)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(file.read_bytes())
    print(
        "Two collars; two senses, three source settings, four timed apertures and four bids; all minimal completions settle without loss."
    )
