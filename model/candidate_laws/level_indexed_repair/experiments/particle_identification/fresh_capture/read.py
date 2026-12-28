"""Match every paid task and locate holding and inventory differences by station."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CAL = (
    HERE.parents[1]
    / "local_service/screening/neutral_field/probe/fixed_sites/blind_meter"
)
library = runpy.run_path(str(CAL / "donors/pair/read.py"))


def channels(doors):
    words = library["parity_basis"](doors)["siteSignatures"] + [0]
    all_weights = [(2, [(w >> k) & 1 for w in words]) for k in range(10)]
    all_weights += [(3, w) for w, _ in library["ternary"](doors).values()]
    _, selected, _ = library["inventory"](doors)
    all_weights.append((3, selected))
    result = []
    for modulus, w in all_weights:
        offsets = [
            [0, (w[u] - w[a]) % modulus, (2 * w[u] - w[a] - w[b]) % modulus]
            for u, (a, b, c) in enumerate(doors)
        ]
        assert all(
            (offsets[u][(h + 1) % 3] - offsets[u][h] + w[v] - w[u]) % modulus == 0
            for u, row in enumerate(doors)
            for h, v in enumerate(row)
        )
        result.append((modulus, w, offsets))
    return result


def localization(doors, components):
    """One extra holding and the whole source signature at a single target."""
    n = len(doors)
    feasible = []
    for s in range(n):
        for t in range(n):
            if t == s:
                continue
            for full in range(3):
                for vacant in range(3):
                    if all(
                        (w[t] + off[t][full] - off[t][vacant] - w[s]) % m == 0
                        for m, w, off in components
                    ):
                        feasible.append((s, t, full, vacant))
    expected = {
        (s, t, h, (h + 1) % 3)
        for t, row in enumerate(doors)
        for h, s in enumerate(row)
        if s < n
    }
    assert set(feasible) == expected and len(expected) == 108
    assert len({tuple(w[u] for _, w, _ in components[:10]) for u in range(n)}) == 38
    return dict(
        tested=n * (n - 1) * 9, feasible=len(feasible), nonAdjacent=0, equalFinalDoor=0
    )


def score():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((CAL / "books.json.gz").read_bytes()))
    out = {}
    for priority, record in data.items():
        d, pr = record["doors"], record["priority"]
        assert d == old["6200/standard"]["doors"]
        components = channels(d)
        assert [components[-1][1][u] for u in (8, 2, 7, 20, 33, 23)] == [
            1,
            2,
            0,
            0,
            0,
            0,
        ]
        for key, setting in record["cases"].items():
            target = int(key)
            states = {}
            raw = {}
            donor_probes = {}
            for mode, row in setting["trials"].items():
                donor = {
                    "positive": 8,
                    "negative": 2,
                    "replacement": 7,
                    "marked": 8,
                    "blank": None,
                }[mode]
                initial = setting["hands"]
                hand = initial.copy()
                stock = Counter({2: 1, 8: 1})
                ledger = [Counter() for _ in components]
                credit = Counter()
                local = {}
                tapes = {}
                events = {}
                for stage, grant in (("capture", donor), ("release", 7), ("task", 20)):
                    tape = row["stages"][stage]
                    tapes[stage] = tape
                    # Local credit is the recipient's count of actual receipts.
                    clocks = credit.copy()
                    counts = library["contacts"](tape, d, pr, hand)
                    assert sum(sum(c[:3]) for c in counts) <= 1
                    if grant is not None:
                        stock[grant] += 1
                        for charge, (_, w, _) in zip(ledger, components):
                            charge[grant] += w[grant]
                    transfers = []
                    for u, c in enumerate(counts):
                        credit[u] += sum(c[3:])
                        stock[u] += sum(c[3:]) - sum(c[:3])
                        for j, count in enumerate(c[:3]):
                            v = d[u][j]
                            if count:
                                assert count == 1 and v < len(d)
                                mark = next(
                                    z >> 3 for z in bytes.fromhex(tape[u]) if z % 8 == j
                                )
                                transfers.append([u, v, clocks[u], clocks[v] + 1, mark])
                                for charge, (_, w, _) in zip(ledger, components):
                                    charge[u] -= w[v]
                                    charge[v] += w[v]
                    assert all(n in (0, 1) for n in stock.values())
                    for mtr, (mod, w, off) in zip(ledger, components):
                        for u in range(38):
                            start = int(u in (2, 8))
                            assert (
                                mtr[u]
                                - (stock[u] - start) * w[u]
                                - off[u][hand[u]]
                                + off[u][initial[u]]
                            ) % mod == 0
                    local[stage] = (dict(stock), [dict(c) for c in ledger])
                    events[stage] = transfers
                for u in (2, 8):
                    branch = hand.copy()
                    words = row["sourceProbes"][str(u)]
                    c = library["contacts"](words, d, pr, branch)
                    assert all(
                        stock[v] + int(v == u) + sum(r[3:]) - sum(r[:3]) in (0, 1)
                        for v, r in enumerate(c)
                    )
                    first = next(v % 8 for v in bytes.fromhex(words[u]) if v % 8 < 3)
                    assert c[u][first] > 0
                    donor_probes[mode, u] = d[u][first]
                if mode == "blank":
                    c = library["contacts"](row["secondTaskGrant"], d, pr, hand.copy())
                    assert (
                        c[20][d[20].index(target)] == 1
                        and sum(sum(a[:3]) for a in c) == 1
                    )
                states[mode] = local
                raw[mode] = tapes
                if mode == "blank":
                    assert not any(events.values())
                else:
                    had_incoming = int(mode in ("positive", "negative", "marked"))
                    label = int(mode == "marked")
                    assert events["capture"] == (
                        [[donor, 7, 0, 1, label]] if had_incoming else []
                    )
                    assert events["release"] == [[7, 20, had_incoming, 1, label]]
                    assert events["task"] == [[20, target, 1, 1, label]]
            summaries = {}
            for mode in ("positive", "negative", "replacement", "marked"):
                snapshots = {}
                for stage, trap in (("capture", 7), ("release", 20), ("task", target)):
                    stock, charge = states[mode][stage]
                    base, basecharge = states["blank"][stage]
                    ds = {
                        u: stock.get(u, 0) - base.get(u, 0)
                        for u in range(38)
                        if stock.get(u, 0) != base.get(u, 0)
                    }
                    diff = []
                    for ca, cb, (m, _, _) in zip(charge, basecharge, components):
                        diff.append(
                            {
                                u: (ca.get(u, 0) - cb.get(u, 0)) % m
                                for u in range(38)
                                if (ca.get(u, 0) - cb.get(u, 0)) % m
                            }
                        )
                    assert ds == {trap: 1}
                    source = {
                        "positive": {8: 1},
                        "negative": {2: 2},
                        "marked": {8: 1},
                        "replacement": {},
                    }[mode]
                    assert diff[-1] == source
                    snapshots[stage] = dict(
                        holding=trap,
                        selectedTernary=diff[-1],
                        fullSupport=sorted(set().union(*(r.keys() for r in diff[:-1]))),
                    )
                    if mode in ("positive", "negative"):
                        _, replacement = states["replacement"][stage]
                        u = 8 if mode == "positive" else 2
                        assert all(
                            (c.get(v, 0) - r.get(v, 0)) % m == 0
                            for c, r, (m, _, _) in zip(charge, replacement, components)
                            for v in range(38)
                            if v != u
                        )
                summaries[mode] = snapshots
            for stage in ("release", "task"):
                assert (
                    raw["positive"][stage]
                    == raw["negative"][stage]
                    == raw["replacement"][stage]
                )
                assert raw["marked"][stage] != raw["positive"][stage]
            for mode in setting["trials"]:
                assert (donor_probes[mode, 2], donor_probes[mode, 8]) == (
                    13 if mode == "negative" else 7,
                    5 if mode in ("positive", "marked") else 7,
                )
            out[f"{priority}/{target}"] = summaries
    return dict(observers=out, localization=localization(d, components[:-1]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = score()
    raw = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as f:
            f.write(raw)
    assert path.read_text() == raw
    print(
        "20 paid preparations, 40 donor probes and exact localization:",
        result["localization"],
    )
