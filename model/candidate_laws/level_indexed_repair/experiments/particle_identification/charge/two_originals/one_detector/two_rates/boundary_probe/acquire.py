"""Freely clear exterior purchases from the actual original or truncated science flight."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parent / "acquire.py"))
OLD = NATIVE["OLD"]
reserve, advance = NATIVE["reserve"], NATIVE["advance_reserved"]
DONORS = (6, 4, 12, 34)
PROGRAMME = (17, 34, 14, 18, 0, 0)


def versions(bank):
    return bank.credit + bank.debit


def fresh(bank, previous):
    return {
        int(u): bank.words(int(u))[previous[u] :].tobytes().hex()
        for u in np.flatnonzero(versions(bank) != previous)
    }


def trial(origin, donor, cut, programme=PROGRAMME, park_after=False):
    # Leave one unspent reservation so withdrawal controls need no artificial
    # full-clearance odometer; the parked unit goes to the inactive reservoir.
    bank = reserve(origin, [donor, *programme, 36])
    start = versions(bank)
    advance(bank, [donor], limit=0)
    if cut is None:
        advance(bank)
    else:
        for count in range(cut):
            for _ in range(2):
                bank.advance(limit=1)
                if int(bank.debit.sum() - origin.debit.sum()) == count + 1:
                    break
            else:
                raise AssertionError("Science flight did not make the next payment")
    source = fresh(bank, start)
    at = np.flatnonzero(bank.stock[:-1] > origin.stock[:-1]).tolist()
    assert len(at) == 1
    if cut is not None or park_after:
        bank.stock[at[0]] -= 1
        bank.stock[bank.a.sink] += 1
    steps = []
    for u in programme:
        before = versions(bank)
        advance(bank, [u])
        steps.append(fresh(bank, before))
    return dict(cut=cut, endpoint=at[0], source=source, steps=steps)


def collect():
    panels = []
    for reverse in (False, True):
        origin, info = OLD["commission"](False, reverse, None, True)
        panel = dict(
            reverse=reverse,
            doors=info["doors"],
            priority=info["priority"],
            opening={
                k: getattr(origin, k).tolist()
                for k in ("stock", "hand", "debit", "credit", "mask")
            },
            original={},
            other={},
        )
        for donor in range(38):
            if donor in DONORS:
                cases = {str(k): trial(origin, donor, k) for k in range(7)}
                cases["intact"] = trial(origin, donor, None)
                panel["original"][donor] = cases
            else:
                # Qualify a distinct new source solely on its final science payment
                # and Ada's original local receipt before considering its probe.
                b = OLD["funded"](origin, donor)
                u = 0
                if int(b.credit[u] - origin.credit[u]) == 1:
                    w = b.words(u)[versions(origin)[u] :]
                    if len(w) == 1 and w[0] % 8 == 3 + info["priority"][u].index(5):
                        panel["other"][donor] = trial(origin, donor, None)
        panels.append(panel)
    return panels


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if parser.parse_args().record:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced the four original sources, seven withdrawal positions and all further eligible intakes in each order."
    )
