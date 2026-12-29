"""Assay the localized conserved residue of the actual two-product releases."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ORDER = runpy.run_path(str(HERE.parent / "acquire.py"))
PI = HERE.parents[5]
PAIR = runpy.run_path(str(PI / "joint/pair_line/acquire.py"))
S = PAIR["sphere"]
RING, RIM = ORDER["RING"], ORDER["RIM"]
A, B = RING[3:5]
LEADS = {
    32674328: [32674328, 32674307, RIM[4], B, A],
    32674332: [32674332, 32674309, RIM[4], B, A],
    33360898: [33360898, 32674309, RIM[4], B, A],
}
REPORTER = 32674309


def build(width):
    with gzip.open(PI / "joint/recurring_charge/books.json.gz") as f:
        old = json.load(f)
    reporters, support = old["reporters"], old["support"]
    sites = sorted(set(RING + RIM).union(*LEADS.values()))
    groups = []
    for priority in (0, 1):
        bare, ids, roster = PAIR["lab"]["apparatus"](width, priority, False, reporters)
        names = {j: u for u, j in ids.items()}
        for u in set(sites).union(*(S.chart(u) for u in sites)):
            roster[str(u)] = [
                list(S.chart(u)),
                [names[int(j)] for j in bare.a.priority[ids[u]] if j >= 0],
            ]
        for routed in (False, True):
            stock = np.zeros_like(bare.a.stock)
            hand = np.zeros_like(bare.a.hand)
            stock[[ids[u] for u in RING]] = 1
            hand[[ids[u] for u in RING]] = ORDER["HANDS"]
            if routed:
                for route in LEADS.values():
                    for u, v in zip(route, route[1:]):
                        stock[ids[u]] = 1
                        hand[ids[u]] = S.chart(u).index(v)
            cold = S.Settlement(replace(bare.a, stock=stock, hand=hand)).advance()
            assert cold.settled and not PAIR["counts"](cold).any()

            def audit(bank):
                return dict(
                    prices=PAIR["prices"](bank, ids, sites),
                    assay=PAIR["inventory"](bank, ids, reporters),
                )

            def admit(bank, grants):
                local = [ids[u] for u in grants]
                child = S.reserve(bank, local)
                S.advance_reserved(child, local, limit=0)
                return child

            def one(bank, u):
                before = PAIR["counts"](bank)
                status = int(PAIR["mounted"](bank, [ids[u]]))
                return [status, PAIR["delta"](bank, before)]

            initial = audit(cold)
            cases = {}
            if not routed:
                for key in ("AB", "BA"):
                    bank = cold
                    stages = []
                    for code in key:
                        u = A if code == "A" else B
                        bank = admit(bank, [u, u])
                        cuts = []
                        while not bank.settled:
                            before = PAIR["counts"](bank)
                            bank.advance(limit=1)
                            words = PAIR["delta"](bank, before)
                            if words:
                                cuts.append(dict(words=words, panel=audit(bank)))
                        stages.append(cuts)
                    cases[key] = stages
            else:
                for donor in [None, *LEADS]:
                    for enable in (False, True):
                        bank = cold
                        feed = []
                        if donor is not None:
                            bank = admit(bank, [donor])
                            feed = [one(bank, u) for u in LEADS[donor][:-1]]
                        fed = audit(bank)
                        bank = admit(bank, [A] if enable else [])
                        cuts = []
                        while not bank.settled:
                            before = PAIR["counts"](bank)
                            bank.advance(limit=1)
                            words = PAIR["delta"](bank, before)
                            if words:
                                cuts.append(dict(words=words, panel=audit(bank)))
                        end = audit(bank)
                        # An always-addressed positive close on the reporter's own clock.
                        gate = RIM[4]
                        child = admit(bank, [gate] * 4)
                        close = []
                        for _ in range(3):
                            close.append(one(child, gate))
                            if str(REPORTER) in close[-1][1]:
                                break
                        cases[f"{donor}/{int(enable)}"] = dict(
                            feed=feed, fed=fed, cuts=cuts, end=end, close=close
                        )
            groups.append(
                dict(
                    priority=priority,
                    routed=routed,
                    roster=roster,
                    cold=initial,
                    cases=cases,
                )
            )
    return dict(
        ring=RING,
        rim=RIM,
        leads=LEADS,
        sites=sites,
        support=support,
        reporters=reporters,
        groups=groups,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    result = build(4)
    assert result == build(7)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Both source orders, three common-inlet preparations and controls reproduce on both collars."
    )
