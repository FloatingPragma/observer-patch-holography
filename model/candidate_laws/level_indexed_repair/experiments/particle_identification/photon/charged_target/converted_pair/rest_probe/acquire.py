"""Probe the same optical catch and read both ends of each unrestricted payment."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OPTICS = run_path(str(HERE.parent / "opened_x.py"))
LAB = OPTICS["LAB"]
X, R, L, D, N = (OPTICS[k] for k in ("X", "R", "L", "D", "N"))
P = LAB["peers"](R)[1]
SITES = dict(X=X, R=R, L=L, P=P, D=D, N=N)


def grant(bank, ids, sites):
    admissions = [ids[u] for u in sites]
    child = LAB["reserve"](bank, admissions)
    LAB["admit"](child, admissions, limit=0)
    return child


def one(bank, ids, u, v):
    ticket = OPTICS["FIRST"]["one"](bank, ids, u, v)
    return [*ticket, int(bank.credit[ids[u]]), int(bank.credit[ids[v]])]


def local_price(bank, ids, u):
    existing, price, event = OPTICS["EXP"]["assay"](bank, ids, u)
    assert not existing
    return [price, LAB["peers"](u)[event[0]]]


def witness(bank, ids, amount):
    """Give R one opportunity on its normal lane, recording the payee's side."""
    u, v = ids[R], ids[P]
    copy = grant(bank, ids, [R] * amount)
    credit, debit = int(copy.credit[v]), int(copy.debit[u])
    for _ in range(2):
        lane = int(copy.progress[0]) % 2
        copy.advance(limit=1)
        if lane == u % 2 or copy.settled:
            break
    if copy.debit[u] == debit:
        assert copy.credit[v] == credit
        return None
    assert copy.debit[u] in (debit + 1, debit + 2) and copy.credit[v] == credit + 1
    return [
        R,
        P,
        int(copy.words(u)[debit + int(copy.credit[u])]),
        int(copy.words(v)[-1]),
        int(copy.credit[u]),
        int(copy.credit[v]),
    ]


def snapshot(bank, ids):
    return dict(
        past={k: bank.words(ids[u]).tobytes().hex() for k, u in SITES.items()},
        counts=[int(bank.debit.sum()), int(bank.credit.sum())],
        steps=[],
        bids=[],
        work={
            "X": local_price(bank, ids, X),
            "R": local_price(bank, ids, R),
            "after": None,
        },
    )


def experiment(bank, ids, exit_site, on):
    row = snapshot(bank, ids)
    if not on:
        return row
    test = grant(bank, ids, [R])
    row["steps"].append(one(test, ids, R, X))
    occupied = row["work"]["X"][0] == 1
    if occupied:
        row["steps"].append(one(test, ids, X, exit_site))
    row["bids"] = [witness(test, ids, f) for f in (0, 1)]
    cost = next(k for k, w in enumerate(row["bids"]) if w is not None)
    row["work"]["after"] = [cost, P]
    if occupied:
        row["steps"].append(
            one(
                test,
                ids,
                exit_site,
                LAB["peers"](exit_site)[int(test.hand[ids[exit_site]])],
            )
        )
    else:
        n = int(test.debit.sum())
        test.advance()
        assert int(test.debit.sum()) == n
    return row


def finish(bank, ids, sites):
    child = grant(bank, ids, sites)
    child.advance()
    assert child.settled
    return child


def archive_delta(before, after, ids):
    changes = np.flatnonzero(
        (after.credit + after.debit) != (before.credit + before.debit)
    )
    selected = set(changes.tolist())
    names = {i: u for u, i in ids.items() if i in selected}
    assert len(names) == len(changes)
    return {
        names[i]: after.words(i)[int(before.credit[i] + before.debit[i]) :]
        .tobytes()
        .hex()
        for i in changes
    }


def matched(width, sense, real, ids):
    mesh, ref_ids, _ = OPTICS["DRIVE"]["mount"](width, sense, "blank", "V-first")
    assert ref_ids == ids
    vacancies = [ids[u] for u in (P, 32670725, L)]
    assert not real.credit[vacancies].any() and not real.debit[vacancies].any()
    opening, _, launches = OPTICS["DRIVE"]["mount"](width, sense, "flight", "V-first")
    inventory = opening.stock.copy()
    inventory[vacancies] = 0
    parked = LAB["SP"]["Settlement"](
        replace(opening, stock=inventory, hand=real.a.hand.copy())
    ).advance()
    changed = finish(parked, ids, launches)
    assert all(
        np.array_equal(getattr(real, k), getattr(changed, k))
        for k in ("hand", "credit", "debit", "mask", "page")
    )
    assert all(
        np.array_equal(real.words(i), changed.words(i))
        for i in np.flatnonzero(real.credit + real.debit)
    )
    real = changed
    inventory = mesh.stock.copy()
    inventory[vacancies] = 0
    mesh = replace(mesh, stock=inventory)
    # Compute matched opening doors from historical tickets on both ends.
    ready = real.a.hand.copy()
    for i in np.flatnonzero(real.debit):
        ready[i] = (ready[i] + int(real.debit[i])) % 3
    blank = LAB["SP"]["Settlement"](replace(mesh, hand=ready)).advance()
    assert np.array_equal(blank.hand, real.hand)
    difference = real.stock.astype(int) - blank.stock
    assert np.flatnonzero(difference).tolist() == [ids[X]] and difference[ids[X]] == 1
    starts = {"blank": blank, "flight": real}
    terminal = {}
    rows = {}
    for name, bank in starts.items():
        beam = grant(bank, ids, [R])
        received = one(beam, ids, R, X)
        returned = one(beam, ids, X, R) if name == "flight" else None
        bids = [witness(beam, ids, k) for k in (0, 1)]
        cost = next(i for i, v in enumerate(bids) if v)
        proper = grant(beam, ids, [R] * cost)
        job = one(proper, ids, R, P)
        wait = LAB["reserve"](proper, [])
        wait.advance()
        options = {}
        for u in (X, R):
            end = finish(wait, ids, [u])
            assert int(end.stock[end.a.sink]) == 0
            terminal[name, u] = end
            options[str(u)] = archive_delta(wait, end, ids)
        rows[name] = dict(
            start=sum(int(bank.debit[i]) for i in [ids[X], ids[R]]),
            received=received,
            returned=returned,
            bids=bids,
            job=job,
            cleared=archive_delta(proper, wait, ids),
            options=options,
        )
    target = terminal["flight", R]
    for (name, u), b in terminal.items():
        equivalent = all(
            np.array_equal(getattr(target, k), getattr(b, k))
            for k in (
                "stock",
                "hand",
                "page",
                "mask",
                "front",
                "known",
                "offer",
                "ack",
                "direct",
                "first",
            )
        )
        assert equivalent == ((name, u) in (("blank", X), ("flight", R)))
        if equivalent:
            assert target.progress[0] % 2 == b.progress[0] % 2
    # A cleared single incoming grant has one possible ordinary paid path,
    # regardless of which of the two lanes gets the first opportunity.
    return rows


def take(width):
    rows, balances = {}, {}
    for sense in (-1, 1):
        for c in ("flight", "last", "blank"):
            for aim, v in (("X", X), ("N", N)):
                for direction, e in (("R", R), ("L", L)):
                    bank, ids = OPTICS["flight"](
                        width, sense, c, v, assay=False, x_door=LAB["peers"](X).index(e)
                    )
                    for op in ("probe", "off"):
                        rows[f"{sense}/{c}/{aim}/{direction}/{op}"] = experiment(
                            bank, ids, e, op == "probe"
                        )
                    if c == "flight" and v == X and e == R:
                        balances[sense] = matched(width, sense, bank, ids)
    return rows, balances


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    small = take(3)
    assert small == take(4)
    for data, name in zip(small, ("books.json.gz", "balance.json.gz"), strict=True):
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / name
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
    print("Matched all preparations and both restoration controls on two collars.")
