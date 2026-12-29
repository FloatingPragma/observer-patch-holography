"""Continue the two source orders on Level 202 and on an uncut Level 1 sphere."""

from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ACQ = runpy.run_path(str(HERE / "acquire.py"))
S, LAB, RING, RIM = (ACQ[k] for k in ("S", "LAB", "RING", "RIM"))
SMALL = runpy.run_path(str(HERE.parents[2] / "cyclic/levels/acquire.py"))


def mounting(level, width):
    if level == 202:
        mesh, ids, stock = LAB["apparatus"](width)
        ring, rim = RING, RIM
        chart = {u: S.chart(u) for u in ring + rim}
        bank_type = S.Settlement
    else:
        chart, ring, rim, _, _ = SMALL["check"]["mounting"]()
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        assert mesh.sink == 160
        ids = {i: i for i in range(mesh.sink)}
        mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
        stock = np.zeros_like(mesh.stock)
        stock[list(ring)] = 1
        bank_type = SMALL["Settlement"]
    hands = np.zeros_like(mesh.hand)
    sites = list(ring + rim)
    for i, (u, v) in enumerate(zip(ring, rim, strict=True)):
        hr = (chart[u].index(v) - S.chart(RING[i]).index(RIM[i])) % 3
        hands[ids[u]] = (ACQ["HANDS"][i] + hr) % 3
        turn = (chart[v].index(u) - S.chart(RIM[i]).index(RING[i])) % 3
        hands[ids[v]] = turn
        sites.extend(
            chart[v][(k + turn) % 3] for k in range(3) if S.chart(RIM[i])[k] != RING[i]
        )
    names = {j: u for u, j in ids.items()}
    roster = {}
    for u in sites:
        j = ids[u]
        roster[u] = [
            [names.get(int(v)) for v in mesh.near[j]],
            [names[int(v)] for v in mesh.priority[j] if v >= 0],
        ]
    return (
        bank_type(replace(mesh, hand=hands, stock=stock)).advance(),
        ids,
        sites,
        roster,
    )


def next_stage(bank, ids, sites, grants):
    local = [ids[sites[i]] for i in grants]
    child = S.reserve(bank, local)
    S.advance_reserved(child, local)
    assert child.settled
    old = bank.credit + bank.debit
    books = {u: child.words(ids[u])[int(old[ids[u]]) :].tobytes().hex() for u in sites}
    assert sum(len(w) // 2 for w in books.values()) == int(
        (child.credit + child.debit - old).sum()
    )
    return child, {u: w for u, w in books.items() if w}


def threshold_panel(bank, ids, sites, roster):
    mounted = ACQ["TRI"]["PAIR"]["NATIVE"]["mounted"]
    rows = {}
    for u in sites[6:12]:
        j = ids[u]
        fork = S.reserve(bank, {j: 4})
        proofs = []
        cost = 0
        while len(proofs) < 3:
            result = mounted(fork, [j])
            if result == 8:
                cost += 1
                assert cost <= 4
                S.advance_reserved(fork, [j], limit=0)
                continue
            assert result == 0
            k = int(fork.words(j)[-1])
            v = roster[u][0][k]
            receipt = int(fork.words(ids[v])[-1])
            assert 3 <= receipt < 6 and roster[v][1][receipt - 3] == u
            proofs.append([cost, k, v, receipt])
        rows[u] = proofs
    return rows


def run(level, width=None):
    cold, ids, sites, roster = mounting(level, width)
    assert cold.settled and not cold.credit.any()
    records, panels = {}, {}
    panels["cold"] = threshold_panel(cold, ids, sites, roster)
    for a, b in ((3, 4), (4, 3)):
        mid, one = next_stage(cold, ids, sites, [a, a])
        end, two = next_stage(mid, ids, sites, [b, b])
        panels[f"{a}{b}"] = [
            threshold_panel(cut, ids, sites, roster) for cut in (mid, end)
        ]
        records[f"{a}{b}"] = {
            "science": [one, two],
            "late": {n: next_stage(end, ids, sites, [2] * n)[1] for n in (0, 1, 2, 3)},
        }
    return dict(sites=sites, roster=roster, records=records), panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    big = run(202, 3)
    assert big == run(202, 6)
    small = run(1)
    for index, name in enumerate(("continuation.json.gz", "thresholds.json.gz")):
        raw = json.dumps(
            {"202": big[index], "1": small[index]},
            sort_keys=True,
            separators=(",", ":"),
        ).encode()
        target = HERE / name
        if sys.argv[1:] and not target.exists():
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Reproduced the stages, catcher prices and late probes on complete Level 1 and physical Level 202."
    )
