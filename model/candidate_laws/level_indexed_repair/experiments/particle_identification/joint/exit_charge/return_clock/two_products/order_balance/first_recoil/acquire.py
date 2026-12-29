"""Price actual reciprocal contacts at capture and use both to fund the emitter."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parent / "continuation.py"))
ORDER, S = BASE["ACQ"], BASE["S"]
N = ORDER["TRI"]["PAIR"]["NATIVE"]
RING, RIM = ORDER["RING"], ORDER["RIM"]
SITES = RING + RIM


def run(width):
    mesh, ids, stock = ORDER["LAB"]["apparatus"](width)
    groups = []
    for reverse in (False, True):
        priority = mesh.priority
        if reverse:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        roster, cases = {}, {}

        def pay(b, u):
            start = N["counts"](b)
            code = N["mounted"](b, [ids[u]])
            assert code in (0, 8)
            tape = N["delta"](b, start)
            for key in tape:
                v = int(key)
                incoming = [
                    2 * mesh.names[j // 2] + int(j % 2)
                    for j in priority[ids[v]]
                    if j >= 0
                ]
                entry = [list(S.chart(v)), incoming]
                assert roster.setdefault(key, entry) == entry
            return [code, tape]

        for i, histories in ((3, (None, 4)), (4, (None, 3))):
            u, c, j = RING[i], RIM[i], RING[2 if i == 3 else 5]
            outer = RIM[2 if i == 3 else 5]
            external = S.chart(c)[0]
            nodes = u, c, j

            def report(b):
                local = {}
                panel = ORDER["PROBE"]["prices"](
                    b, ids, nodes, local, through_cost=True
                )
                for v, pair in local.items():
                    as_lists = [list(row) for row in pair]
                    assert roster.setdefault(str(v), as_lists) == as_lists
                return panel

            def threshold(base, v):
                unit = ids[v]
                bank = S.reserve(base, {unit: 5})
                paid = []
                cost = 0
                while cost <= 5:
                    step = pay(bank, v)
                    paid.append(step)
                    if str(u) in step[1]:
                        return paid
                    if step[0] == 8:
                        S.advance_reserved(bank, [unit], limit=0)
                        cost += 1
                raise AssertionError("Return threshold exceeded fixture range")

            def joint(base, budget, first):
                grants = [ids[c]] * 3 + [ids[j]] * budget
                b = S.reserve(base, grants)
                S.advance_reserved(b, grants, limit=0)
                records = []
                for v in (c, j) if first == "catcher" else (j, c):
                    for _ in range(3):
                        step = pay(b, v)
                        records.append(step)
                        if step[0] == 8 or str(u) in step[1]:
                            break
                    else:
                        raise AssertionError("Three doors missed the emitter")
                return dict(returns=records, source=[pay(b, u), pay(b, u)])

            for prior in histories:
                modes = ["science", "off", "alternate"]
                if i == 3 and prior is None:
                    modes += ["preturned", "preturned-off"]
                for mode in modes:
                    hands = np.zeros_like(mesh.hand)
                    hands[[ids[v] for v in RING]] = ORDER["HANDS"]
                    if mode.startswith("preturned"):
                        hands[ids[j]] = (hands[ids[j]] + 1) % 3
                    if mode == "alternate":
                        for donor, target in ((external, c), (outer, j)):
                            hands[ids[donor]] = S.chart(donor).index(target)
                        hands[ids[u]] = (hands[ids[u]] + 2) % 3
                    cold = S.Settlement(
                        replace(mesh, stock=stock, hand=hands, priority=priority)
                    ).advance()
                    if prior is None:
                        start, past = cold, {}
                    else:
                        start, past = BASE["next_stage"](
                            cold, ids, SITES, [prior, prior]
                        )
                    before = report(start)
                    incoming = []
                    if mode in ("science", "preturned"):
                        grants = [ids[u]] * 2
                        bank = S.reserve(start, grants)
                        S.advance_reserved(bank, grants, limit=0)
                        while not incoming:
                            counts = N["counts"](bank)
                            bank.advance(limit=1)
                            tickets = N["delta"](bank, counts)
                            if tickets:
                                incoming.append(tickets)
                    elif mode == "alternate":
                        grants = [ids[external]] * 2 + [ids[outer]] * 2
                        bank = S.reserve(start, grants)
                        S.advance_reserved(bank, grants, limit=0)
                        for v in (external, outer):
                            code, tickets = pay(bank, v)
                            assert code == 0
                            incoming.append(tickets)
                    else:
                        bank = start
                    cases[f"{i}/{prior}/{mode}"] = dict(
                        past=past,
                        before=before,
                        incoming=incoming,
                        after=report(bank),
                        costs=[threshold(bank, v) for v in (c, j)],
                        probes={
                            f"{n}/{who}": joint(bank, n, who)
                            for n in (1, 2)
                            for who in ("catcher", "relay")
                        },
                    )
        groups.append(dict(roster=roster, cases=cases))
    return dict(ring=RING, rim=RIM, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = run(3)
    assert data == run(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "All first-contact probes reproduce at both collar widths for both receiving priorities."
    )
