"""Independently read number counts and overlap from the endpoint notebooks alone."""

import argparse
from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def decode(sample, doors, drain):
    emitted, received, local = {}, {}, {}
    absorbed = []
    for s, text in sample.items():
        u = int(s)
        ordered = sorted(v for v in doors[u] if v // 2 % 257 != 139)
        n = Counter()
        credit = 0
        local[u] = []
        for entry, word in enumerate(bytes.fromhex(text), 1):
            code, tag = word % 8, word // 8
            if code < 3:
                v = doors[u][code]
                key = (u, v)
                n[key] += 1
                ticket = (u, code, n[key])
                incoming = False
                if v // 2 == drain:
                    absorbed.append(
                        dict(gate=u, ticket=ticket, credit=credit, entry=entry, tag=tag)
                    )
                else:
                    assert v // 2 % 257 != 139 and ticket not in emitted
                    emitted[ticket] = (u, v, tag)
            else:
                v = ordered[code - 3]
                key = (v, u)
                n[key] += 1
                credit += 1
                incoming = True
                ticket = (v, doors[v].index(u), n[key])
                assert ticket not in received
                received[ticket] = (v, u, tag)
            local[u].append((incoming, v, tag, credit, entry))
    assert emitted == received
    odometer = Counter((u, k) for u, k, _ in emitted)
    odometer.update(tuple(d["ticket"][:2]) for d in absorbed)
    return local, absorbed, odometer


def score():
    d = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    a, b = d["sources"]
    J = d["junction"]
    L, R = d["detectors"]
    data = {}
    count = {}
    patterns = {}
    sideCounts = {}
    for key, case in d["shots"].items():
        setting, mode, label = key.split("/")
        loc, out, od = decode(
            case["books"], {int(u): r for u, r in d["doors"].items()}, d["drain"]
        )
        n = tuple(sum(x["gate"] == v for x in out) for v in (L, R))
        assert sum(n) == len(out) == (1 if mode in ("A", "B") else 2)
        for u in [a] if mode == "A" else [b] if mode == "B" else [a, b]:
            assert loc[u][0][0:2] == (False, J)
        first = next(e for e in loc[J] if not e[0])
        jtags = [e[2] for e in loc[J] if e[0] and e[1] in (a, b)]
        if mode == "same":
            assert first[3] == 2 and {e[1] for e in loc[J][:2]} == {a, b}
        if mode == "apart":
            assert first[3] == 1 and [e[1] for e in loc[J] if e[0]][:2] == [b, a]
        if mode == "clear":
            assert (
                case["delay"]["priorCollections"] == 1
                and case["delay"]["secondSourceEntry"] == 0
            )
        if mode in ("apart", "same") and label == "different":
            assert jtags[:2] == ([2, 1] if mode == "apart" else [1, 2])
            assert first[2] == (2 if mode == "apart" else 3)
        if mode not in ("A", "B"):
            old = sideCounts.setdefault(setting, od)
            assert old == od
        count[key] = n
        patterns[key] = first
        if label == "different":
            data[setting + "/" + mode] = dict(
                occupancy=n,
                firstMixerIssue=first,
                absorptions=out,
                totalIssues=sum(od.values()),
                activeDirectedDoors=len(od),
            )
    ws = ("42", "2", "15", "0")
    baseline = {}
    for mode in ("A", "B", "same", "apart", "clear"):
        values = [count[f"{w}/{mode}/blank"] for w in ws]
        baseline[mode] = values
        if mode in ("A", "B"):
            assert values == [(1, 0), (0, 1), (1, 0), (0, 1)]
        else:
            assert values == [(2, 0), (0, 2), (1, 1), (1, 1)]
    # Validate all listed secondary tag and delay comparisons, including any
    # distinguishable payload difference without assigning identities after overlap.
    for w, mode, tags in product(
        ws, ("same", "apart", "clear"), ("blank", "same", "different", "swap")
    ):
        assert count[f"{w}/{mode}/{tags}"] == count[f"{w}/same/blank"]
    return dict(
        completeExposures=len(count),
        perOpening=baseline,
        numberTickets=data,
        uniqueDirectedCountsCompared={k: len(v) for k, v in sideCounts.items()},
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    opt = ap.parse_args()
    s = score()
    out = json.dumps(s, indent=2) + "\n"
    target = HERE / "readings.json"
    if opt.record:
        target.write_text(out)
    else:
        assert target.read_text() == out
    print(s["completeExposures"], s["perOpening"], s["uniqueDirectedCountsCompared"])
