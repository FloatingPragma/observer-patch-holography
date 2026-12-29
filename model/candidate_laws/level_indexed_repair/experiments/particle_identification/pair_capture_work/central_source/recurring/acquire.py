"""Switch only the central ready door, then let successive launches freely settle."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
LAW = HERE.parents[4]
attempt = run_path(
    str(LAW / "experiments/particle_identification/photon/loss/acquire.py")
)["attempt"]
C, D = LAB["CENTER"], LAB["CATCH"]
LAUNCH = (148, 153, 397, 148, 153, 397, 148, 153)
admit, reserve = LAB["admit"], LAB["reserve"]
mark, words = LAB["mark"], LAB["words"]


def funding(bank, u):
    cut = int(bank.credit[u] + bank.debit[u])
    old = bank.funding_log.get((u, cut), ())
    admit(bank, [u], limit=0)
    assert bank.funding_log[u, cut] == old + (1,)
    return [u, cut]


def calibrate(cold, homes):
    bank = reserve(cold, {u: 2 for u in homes})
    admit(bank, {u: 2 for u in homes}, limit=0)
    cut = mark(bank)
    ballots = []
    for u in homes:
        assert attempt(bank, u)
        ballots.append(int(bank.words(u)[-1]))
    assert all(0 <= x < 3 for x in ballots)
    return dict(ballots=bytes(ballots).hex(), books=words(bank, cut))


def switch(cold, setting, sites):
    budget = Counter(LAUNCH)
    budget.update({C: 5, **{v: 40 for v in sites}})
    bank = reserve(cold, budget)
    cut = mark(bank)
    funded = []
    for i, v in enumerate(sites):
        u = C if i < setting else v
        funded.append(funding(bank, u))
        if u == C:
            assert attempt(bank, C)
            assert int(bank.a.near[C, int(bank.words(C)[-1])]) == v
    bank.advance()
    assert bank.settled and sum(bank.debit - cold.debit) == setting
    return bank, dict(funded=funded, books=words(bank, cut))


def mobile(bank, source):
    cut = mark(bank)
    f = funding(bank, source)
    bank.advance()
    assert bank.settled
    return dict(funded=f, books=words(bank, cut))


def stopped_segment(bank, source):
    """One incoming grant can move until a vacancy, collection, or a held 389."""
    assert source != C
    cut = mark(bank)
    u = source
    while u != C and u != bank.a.sink and attempt(bank, u):
        u = int(bank.a.near[u, int(bank.words(u)[-1])])
    return u, words(bank, cut)


def substitute(bank, source, cycle, count, enabled):
    funded = funding(bank, source)
    pieces = []
    endpoint, book = stopped_segment(bank, source)
    pieces.append(book)
    refusals, replacements = [], []
    while enabled and endpoint == C:
        v = cycle[count % 3]
        count += 1
        before = int(bank.credit[v] + bank.debit[v])
        assert not attempt(bank, v) and int(bank.credit[v] + bank.debit[v]) == before
        refusals.append([v, before])
        replacements.append(funding(bank, v))
        endpoint, book = stopped_segment(bank, v)
        pieces.append(book)
    return count, dict(
        funded=funded, refusals=refusals, replacements=replacements, pieces=pieces
    )


def redeem(bank):
    cut = mark(bank)
    while attempt(bank, C):
        pass
    before = int(bank.credit[C] + bank.debit[C])
    settled = words(bank, cut)
    cut = mark(bank)
    f = funding(bank, C)
    assert attempt(bank, C)
    return dict(books=settled, refused=before, rescue=f, final=words(bank, cut))


def late_switch(begin, v):
    # Both grants begin on the same settled branch after its first two free
    # flights. A single setup issue at 389 can be replaced at its actual payee.
    result, baselines = {}, []
    for source in (False, True):
        bank = reserve(begin, [C, v, 148, 153])
        cut = mark(bank)
        f = funding(bank, C if source else v)
        if source:
            assert attempt(bank, C) and int(bank.a.near[C, int(bank.words(C)[-1])]) == v
        local = words(bank, cut)
        cut = mark(bank)
        bank.advance()
        assert bank.settled and int((mark(bank) - cut)[C]) == 0
        out = dict(funded=f, local=local, clearance=words(bank, cut))
        baselines.append((bank.stock.copy(), bank.hand.copy()))
        out["science"] = {u: mobile(reserve(bank, [u]), u) for u in (148, 153)}
        result["issue" if source else "bypass"] = out
    assert np.array_equal(baselines[0][0], baselines[1][0])
    assert np.flatnonzero(baselines[0][1] != baselines[1][1]).tolist() == [C]
    assert result["issue"]["clearance"] == result["bypass"]["clearance"]
    return result


def acquire():
    arms = {}
    for seed in (1477, 1478):
        op = LAB["prepare"](2, stock=1, seed=seed)
        near = list(map(int, op.near[C]))
        active = list(map(int, np.flatnonzero(op.active[: op.sink])))
        inventory = op.stock.copy()
        inventory[[D, *near]] = 0
        cold = LAB["Settlement"](
            replace(op, stock=inventory, mask=np.zeros_like(op.mask))
        ).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        panel = {"survey": calibrate(cold, active)}
        slot = bytes.fromhex(panel["survey"]["ballots"])[active.index(C)]
        near = near[slot:] + near[:slot]
        for setting in range(4):
            bank, setup = switch(cold, setting, near)
            science = []
            for j, u in enumerate(LAUNCH):
                science.append(mobile(bank, u))
                if (seed, setting, j) == (1478, 1, 1):
                    panel["late"] = late_switch(bank, 390)
            panel[str(setting)] = dict(setup=setup, science=science)
            if setting == 1:
                for name, enabled in (("matching", True), ("stopped", False)):
                    b, setup2 = switch(cold, setting, near)
                    assert setup == setup2
                    count = 0
                    tests = []
                    for u in LAUNCH:
                        count, row = substitute(
                            b, u, near[1:] + near[:1], count, enabled
                        )
                        tests.append(row)
                    panel[name] = dict(science=tests, redemption=redeem(b))
        arms[str(seed)] = panel
    return arms


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All free probes, responding and silenced sources, and redemptions reproduce."
    )
