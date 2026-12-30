"""Buy the first issue independently at specified gravity receipts on matched forks."""

import ctypes
import gzip
import json
import sys
from dataclasses import replace
from importlib import import_module
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE / "paths.py"))["FLIGHT"]
BASE = run_path(str(FLIGHT / "acquire.py"))
A, F, shot, weak, spend = (BASE[k] for k in ("A", "F", "shot", "weak", "spend"))
words = BASE["R"]["new_words"]
engine = import_module(A["Settlement"].__module__)


def command(bank, actions):
    view = engine.View(*(getattr(bank, k).ctypes.data for k in engine.FIELDS))
    actions = np.asarray(actions, dtype=np.int32)
    return engine.native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        actions.ctypes.data,
        len(actions),
    )


def at_receipt(live, home, start, bare, reverse):
    """Pause at a signed receipt, retaining the untouched flight for comparison."""
    cut = live.credit + live.debit
    prefix = words(live, start)
    h = home
    assert list(np.flatnonzero(live.stock[:-1] > 1)) == [h] and live.stock[h] == 2
    control = A["reserve"](live, {})
    control.advance(reverse=reverse)
    assert control.settled and words(control, start) == bare
    after = words(control, cut)
    offers = {}
    for name in ("present", "replacement", "extra"):
        trial = A["reserve"](live, {h: 1} if name == "extra" else {})
        if name == "replacement":
            # Withdraw the arrival into the bench escrow. Admission of a fresh
            # grant restores the bank's total before any subsequent free service.
            trial.stock[h] -= 1
            refused = command(trial, [h])
            assert refused == 8 and words(trial, cut) == {}
            assert command(trial, [-h - 1, 1]) == 0
        elif name == "extra":
            A["advance_reserved"](trial, {h: 1}, limit=0, reverse=reverse)
        assert command(trial, [h]) == 0
        contact = words(trial, cut)
        trial.advance(reverse=reverse)
        assert trial.settled
        suffix = words(trial, cut)
        for u, w in prefix.items():
            assert trial.words(int(u))[start[int(u)] : cut[int(u)]].tobytes().hex() == w
        if name != "extra":
            assert suffix == after and words(trial, start) == bare
        offers[name] = dict(
            refused=int(name == "replacement"),
            fresh=int(name != "present"),
            parked=int(name == "replacement"),
            issue=contact,
            remaining=suffix,
        )
    return dict(
        home=h,
        credit=int(live.credit[h]),
        debit=int(live.debit[h]),
        prefix=prefix,
        free_remainder=after,
        offers=offers,
    )


def capture():
    load = F["BASE"]["load_file"]
    mesh = A["prepare"](202, seed=1477)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    quiet = A["Settlement"](
        replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    ).advance()
    calibrated = F["calibration"]()[0]["panels"]["97"]
    first_flight = load(F["HERE"] / "books.json.gz")["books"]["97"]["flights"]["0"]
    applicants = load(FLIGHT.parent / "books.json.gz")["cases"]
    (key,) = [k for k, v in applicants.items() if v["funding"] == {"12": 1, "25": 4}]
    bare = load(FLIGHT / "books.json.gz")["flights"][key]["7"]
    result = None
    for reverse in (False, True):
        charged, tape = shot(quiet, 5, 97, reverse=reverse)
        assert tape == calibrated["source"]
        science = weak(charged, calibrated["trials"][F["WEAK"]], reverse)
        opening, tape = shot(science, 0, 1, reverse=reverse)
        assert tape == first_flight
        treated, tape, grants = spend(opening, {12: 1, 25: 4}, reverse)
        assert (
            tape == applicants[key]["science"] and grants == applicants[key]["funding"]
        )
        initial = {
            str(h): [int(treated.credit[h]), int(treated.debit[h])] for h in (5, 7)
        }
        start = treated.credit + treated.debit
        live = A["reserve"](treated, {7: 1})
        A["advance_reserved"](live, {7: 1}, limit=0, reverse=reverse)
        cuts = []
        while len(cuts) < 8:
            assert not live.settled
            before = live.credit.copy()
            live.advance(limit=1, reverse=reverse)
            updated = [
                h
                for h in (5, 7)
                if live.credit[h] > before[h]
                and live.credit[h] - treated.credit[h] <= 4
            ]
            for h in updated:
                cuts.append(at_receipt(live, h, start, bare, reverse))
        live.advance(reverse=reverse)
        assert live.settled and words(live, start) == bare
        row = dict(key=key, initial=initial, cuts=cuts)
        if result is not None:
            assert result == row
        result = row
    return result


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; use --record to create the first archive.")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All eight native cuts, three purchases and controls reproduce in both service orders."
    )


if __name__ == "__main__":
    main()
