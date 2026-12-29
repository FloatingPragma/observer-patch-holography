"""Acquire complete local continuations on copies of the paid seed-1480 gate."""

from itertools import pairwise
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "search.py"))
CONT = S["CONT"]


def exposure(
    parent,
    names,
    science,
    reference,
    donor,
    *,
    reverse=False,
    hole=None,
    quiet=False,
    guide=False,
    fund=True,
    catch=False,
):
    receiver = science[-1]
    # Unadmitted reservations allocate tape space when a prepared guide differs.
    bank = CONT["reserve"](parent, [donor, donor, *reference])
    # These are explicitly prepared comparison copies of a single named gate.
    if quiet:
        bank.stock[science[0]] -= 1
        bank.stock[bank.a.sink] += 1
    if hole is not None:
        bank.stock[hole] -= 1
        bank.stock[bank.a.sink] += 1
    if catch:
        assert bank.stock[receiver] == 1
        bank.stock[receiver] -= 1
        bank.stock[bank.a.sink] += 1
    changes = {}
    if guide:
        for u, v in pairwise(reference[1:]):
            door = bank.near[u].tolist().index(v)
            if bank.hand[u] != door:
                changes[u] = [int(bank.hand[u]), door]
                bank.hand[u] = door
    if reverse:
        bank.priority = bank.priority.copy()
        bank.priority[receiver] = bank.priority[receiver, ::-1].copy()
    CONT["admit"](bank, [donor] if fund else [], limit=0)
    debit = bank.debit.copy()
    credit = bank.credit.copy()
    # Read through the expected arrival of both arms, including tied intakes.
    # The service limit is an acquisition stop; the comparison uses dated local books.
    lag = (reference[0] - int(bank.progress[0])) % 2
    for _ in range(max(len(science), len(reference) + lag) - 1):
        bank.advance(limit=1)
    changed = set(
        map(int, np.flatnonzero((bank.debit != debit) | (bank.credit != credit)))
    )
    sites = changed | set(science) | set(reference)
    records = {}
    for u in sorted(sites):
        offset = int(credit[u] + debit[u])
        records[u] = dict(
            address=names[u],
            issue=int(debit[u]),
            credit=int(credit[u]),
            doors=list(map(int, bank.near[u])),
            priority=list(map(int, bank.priority[u])),
            words=bank.words(u)[offset:].tobytes().hex(),
        )
    return dict(
        science=science,
        reference=reference,
        donor=donor,
        funded=fund,
        hole=hole,
        removedScience=quiet,
        emptyReceiver=catch,
        guideChanges=changes,
        reversed=reverse,
        books=records,
    )


def acquire():
    rows = {}
    bank, path, names = S["specimen"](322)
    assert path[0] == 1687 and len(path) == 28
    for extra in (0, 2, 4):
        ref = [1687, *S["guided_path"](bank, path, extra)]
        assert len(ref) == 26 + extra
        for trial, opts in {
            "science": dict(fund=False),
            "both": {},
            "reversed": dict(reverse=True),
            "stop-reference": dict(hole=ref[1]),
            "stop-science": dict(hole=path[1]),
        }.items():
            rows[f"bracket{25 + extra}/{trial}"] = exposure(
                bank, names, path, ref, 1687, guide=True, **opts
            )
            if extra == 0:
                rows[f"caught25/{trial}"] = exposure(
                    bank, names, path, ref, 1687, guide=True, catch=True, **opts
                )
    bank, path, names = S["specimen"]()
    native_ref = [1459, 1578, 1707, 1840]
    guided = [1459, *S["guided_path"](bank, path)]
    assert len(guided) == len(path) == 20
    for label, science, reference, g in (
        ("merge", path[:4], native_ref, False),
        ("joined", path, guided, True),
    ):
        for trial, opts in {
            "science": dict(fund=False),
            "both": {},
            "reversed": dict(reverse=True),
            "stop-reference": dict(hole=1578),
            "stop-science": dict(hole=1582),
        }.items():
            rows[f"{label}/{trial}"] = exposure(
                bank, names, science, reference, 1459, guide=g, **opts
            )
    bank.advance(limit=1)
    science = path[1:]
    assert bank.stock[1582] == 2 and bank.credit[1582] == 803
    for donor in (2410, 2261, 2112):
        reference = S["first_reference"](bank, donor, science)
        # If the donor is on the other lane its first visit is one half later.
        for trial, opts in {
            "both": {},
            "reversed": dict(reverse=True),
            "reference": dict(quiet=True),
            "science": dict(fund=False),
        }.items():
            rows[f"{donor}/{trial}"] = exposure(
                bank, names, science, reference, donor, **opts
            )
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    rows = acquire()
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    for name, row in rows.items():
        target = row["books"][row["science"][-1]]
        print(
            name,
            [
                target["priority"][(x & 7) - 3]
                for x in bytes.fromhex(target["words"])
                if x & 7 >= 3
            ],
        )
