"""Read a spent guide and a held capture; exchange that same capture at three homes."""

import ctypes
import gzip
import json
import sys
from dataclasses import replace
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "outlet_calibration/acquire.py"))
REST, P, METER = (LAB[k] for k in ("REST", "P", "METER"))
D, INNER, B, J, T, N = (32674318, 32674315, 32674330, 32674325, 32674317, 32674335)
X, Y, Z = 32674404, 32674418, 32674326
WORK = (B, INNER, J)
WATCH = (D, INNER, B, J, T, N, X, Y, Z)


def copy(bank, ids):
    return METER["Lab"](METER["clone"](bank, ids, roster=ids, space=80), ids)


def opening(base, ids, kind):
    hand = base.a.hand.copy()
    for u in REST["F"][:-1]:
        hand[ids[u]] = (hand[ids[u]] + 1) % 3
    origin = P.Settlement(replace(base.a, hand=hand)).advance()
    funding = [ids[D if kind == "flight" else B]]
    bank = P.reserve(origin, funding)
    P.advance_reserved(bank, funding)
    assert bank.settled
    lab = copy(bank, ids)
    return lab, lab.pages(origin.credit + origin.debit)


def buy(lab, u):
    """Bid for a single native paid job, recording each refusal on the buyer's copy."""
    b = lab.b
    command = np.asarray([lab.ids[u]], dtype=np.int32)
    cut = LAB["current"](lab)
    for price in range(3):
        status = lab.engine.mounted(
            ctypes.byref(lab.view),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            command.ctypes.data,
            1,
        )
        if status == 0:
            ticket = lab.ticket(u)[:4]
            lab.park(ticket[1])
            return {
                "grants": price,
                "refused": price,
                "ticket": ticket,
                "book": lab.pages(cut),
            }
        assert status == 8 and lab.pages(cut) == {}
        lab.funds(u, 1)
    raise AssertionError("No job at the maximum bid")


def free(lab, reverse):
    b = lab.b
    cut = LAB["current"](lab)
    lab.funds(D, 1)
    b.progress[1] = 0
    assert (
        lab.engine.advance(
            ctypes.byref(lab.view),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            int(reverse),
            -1,
        )
        == 0
        and b.settled
    )
    return {"book": lab.pages(cut), "closing": lab.price_state(WATCH)}


def guide(base, ids, kind, reverse):
    lab, inbound = opening(base, ids, kind)
    result = {"inbound": inbound, "initial": lab.price_state(WATCH), "paired": {}}
    for kept in (True, False):
        opening_lab = copy(lab.b, ids)
        if not kept:
            opening_lab.park(B)
            result["free"] = free(copy(opening_lab.b, ids), reverse)
        shot = copy(opening_lab.b, ids)
        buyers = (D, B) if reverse else (B, D)
        result["paired"]["held" if kept else "parked"] = [buy(shot, u) for u in buyers]
    return result


def survey(lab):
    """Determine a ready door by an actual issue on a separate copy."""
    return {str(u): buy(copy(lab.b, lab.ids), u) for u in WORK}


def exchange(base, ids, kind, arm, fresh, reverse, *, return_lab=False):
    blank, _ = LAB["restored"](base, ids, "flight", "")
    fill = [u for u in WORK if blank.b.stock[ids[u]] == 0]
    original, inbound = LAB["restored"](base, ids, kind, arm)
    lab = copy(original.b, ids)
    for u in fill:
        lab.funds(u, 1)
    first = survey(lab)
    lab.funds(B, fresh)
    cut = LAB["current"](lab)
    while True:
        order = reversed(WORK) if reverse else WORK
        jobs = [
            ids[u] for u in order for _ in range(max(0, int(lab.b.stock[ids[u]]) - 1))
        ]
        if not jobs:
            break
        lab.command(jobs)
    if return_lab:
        return lab
    return {
        "capture": inbound,
        "fill": fill,
        "opening": first,
        "fresh_at_B": fresh,
        "book": lab.pages(cut),
        "closing": survey(lab),
    }


def run(width, priority, reverse):
    base, ids = REST["opening"](width, priority, "normal", True)
    names = {int(i): u for u, i in ids.items()}
    charts = {
        str(u): [list(P.chart(u)), [names.get(int(j)) for j in base.a.priority[ids[u]]]]
        for u in WATCH
    }
    return {
        "charts": charts,
        "guide": {k: guide(base, ids, k, reverse) for k in ("flight", "local")},
        "exchange": {
            name: exchange(base, ids, kind, arm, fresh, reverse)
            for name, kind, arm, fresh in (
                ("flight", "flight", "B", 6),
                ("local", "local", "B", 6),
                ("blank", "flight", "", 7),
                ("six", "flight", "", 6),
            )
        },
    }


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the first archive")
    rows = {}
    for priority in (False, True):
        for reverse in (False, True):
            deck = run(3, priority, reverse)
            assert run(5, priority, reverse) == deck
            rows[f"{int(priority)}/{int(reverse)}"] = deck
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both collars reproduce four inlet and service orders.")


if __name__ == "__main__":
    main()
