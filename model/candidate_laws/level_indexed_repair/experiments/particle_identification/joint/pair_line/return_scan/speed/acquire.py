"""Race two preparations on the same native downstream guide."""

from dataclasses import replace
from functools import lru_cache
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "routes.py"))
J, X, SCIENCE, CLOCKS, RECEIVER = (
    R[k] for k in ("J", "X", "SCIENCE", "CLOCKS", "RECEIVER")
)
BASE = run_path(str(HERE.parent / "acquire.py"))
LAB, DRIVE, D, N, peers = (BASE[k] for k in ("LAB", "DRIVE", "D", "N", "peers"))
history = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))[
    "preparations"
]
mount = lru_cache(maxsize=1)(DRIVE["mount"])


def exposure(width, sense, arm, reverse, source, reference):
    mesh, ids, starts = mount(width, sense, "flight", "V-first")
    stock, hand, prio = mesh.stock.copy(), mesh.hand.copy(), mesh.priority.copy()
    clock = CLOCKS[arm]
    first = X if source in ("return", "miss") else SCIENCE[1]
    landing = N if source == "miss" else X
    for path in (SCIENCE, clock):
        for u, v in zip(path[1:], path[2:]):
            assert mesh.active[ids[u]] and mesh.active[ids[v]]
            stock[ids[u]] = 1
            hand[ids[u]] = peers(u).index(v)
    stock[ids[J]], stock[ids[X]], stock[ids[RECEIVER]] = 1, 0, 0
    for u, v in ((J, first), (X, J), (D, landing)):
        hand[ids[u]] = peers(u).index(v)
    if reverse:
        prio[ids[RECEIVER]] = prio[ids[RECEIVER], ::-1].copy()
    book = LAB["book"]
    cold = LAB["SP"]["Settlement"](
        replace(mesh, stock=stock, hand=hand, priority=prio)
    ).advance()
    assert cold.settled and not book(cold) and not mesh.mask.any()
    supply = [ids[u] for u in starts]
    # One probe at J, optionally followed by an external clock grant.
    probe = [] if source == "none" else [ids[J]]
    ref = [ids[J]] if reference else []
    bank = LAB["reserve"](cold, supply + probe + ref)
    LAB["admit"](bank, supply)
    original = book(bank)
    key = f"{sense}/" + ("diverted" if source == "miss" else "caught")
    assert {str(u): s for u, s in original.items()} == history[key]
    assert set(original).isdisjoint(set(SCIENCE) | set(clock))
    assert bank.settled
    names = {i: u for u, i in ids.items()}
    names[-1] = names[mesh.sink] = None
    changes = {}
    visit = 0

    def step():
        nonlocal visit
        assert visit < 32 and not bank.settled
        n = bank.credit + bank.debit
        bank.advance(limit=1)
        now = bank.credit + bank.debit
        for i in np.flatnonzero(n != now):
            u = names[i]
            changes.setdefault(u, []).append(
                [visit, bank.words(i)[n[i] :].tobytes().hex()]
            )

        visit += 1

    LAB["admit"](bank, probe, limit=0)
    if source in ("return", "miss"):
        while bank.credit[ids[X]] == (source == "return"):
            step()
        if source == "return":
            while not bank.credit[ids[J]]:
                step()
        else:
            while not bank.settled:
                step()
    at_grant = {str(u): bank.words(ids[u]).tobytes().hex() for u in (J, X)}
    LAB["admit"](bank, ref, limit=0)
    # Stop at the last receipt or clearance, before any second-receipt disposal.
    count = int(source in ("direct", "return")) + reference
    while not bank.settled and bank.credit[ids[RECEIVER]] < count:
        step()
    assert bank.credit[ids[RECEIVER]] == count
    charts = {
        str(u): [[names[i] for i in chart[ids[u]]] for chart in (mesh.near, prio)]
        for u in changes
    }
    return {
        "optical": key,
        "before_reference": at_grant,
        "charts": charts,
        "words": changes,
    }


def take(width):
    result = {}
    for sense in (-1, 1):
        for arm in CLOCKS:
            for reverse in (0, 1):
                for source in ("direct", "return"):
                    case = (sense, arm, reverse, source, 1)
                    result["/".join(map(str, case))] = exposure(width, *case)
        for source, reference in (
            ("return", 0),
            ("direct", 0),
            ("miss", 0),
            ("miss", 1),
            ("none", 1),
            ("none", 0),
        ):
            case = (sense, "matched", 0, source, reference)
            result["/".join(map(str, case))] = exposure(width, *case)
        print("Collar", width, "optical sense", sense, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record creates a missing archive.")
    raw = json.dumps(take(8), sort_keys=True, separators=(",", ":")).encode()
    assert raw == json.dumps(take(9), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
