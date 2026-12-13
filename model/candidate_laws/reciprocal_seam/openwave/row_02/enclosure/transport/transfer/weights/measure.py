"""Sharp material odds on the archived contact order, for fresh home draws."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
import subprocess

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms
from .....catalogue_balance import listeners as native

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "readings.json"
EDGES = [(i, (i + 1) % 6) for i in range(6)] + [(i, i + 6) for i in range(6)]


def source(collider):
    """Bind internal ranks and frozen exterior partners to reciprocal records."""
    get = native.native(native.ARCHIVE, collider.resolve() / "docs/LSS")
    chart = json.loads((HERE.parents[1] / "readings.json").read_bytes())
    ids = chart["indices"]
    ranks, exterior = {}, []
    for i, address in enumerate(ids):
        owner, peers, _, rev, row, e = get(address)
        assert owner == chart["sites"][i]
        for s, peer in enumerate(peers):
            t = rev[s]
            key, other, _, back, partner, f = get(peer)
            assert other[t] == address and back[t] == s
            r, p = row[4+s], partner[4+t]
            rank = row[8+2*s] + 256*row[9+2*s]
            assert rank == partner[8+2*t] + 256*partner[9+2*t]
            assert (r >> 4, r & 3, (r >> 2) & 3) == (p >> 4, (p >> 2) & 3, p & 3)
            active = (row[7] >> s) & (partner[7] >> t) & 1
            if active:
                assert rank and r >> 4 in (0, 1) and e[s] == -f[t]
            else:
                assert rank == 0 and r >> 4 == 3 and e[s] == f[t] == -128
            if peer in ids:
                assert active
                ranks[i, ids.index(peer)] = rank
            else:
                assert i >= 6 and r >> 4 in (0, 3)
                exterior.append([i, key, rank, p & 3])
    assert len(ranks) == 24 and len(exterior) == 12
    return dict(ranks=[ranks[a, b] for a, b in EDGES], exterior=exterior)


def prior():
    """Seven equal-weight home choices, then the separate sharp single reader."""
    for name, expected in (
        ("coupled_run", "18e3153e4cdb4ee1e436a6807e6e43aa17cc34e5f7e7bee6fe30abab2518ebc1"),
        ("electric_run", "de9c49ec42ac42407e5ae7b99769b1100e94c415451c8d6a29e5190f2e3c27e5"),
    ):
        assert sha256((HERE.parents[5] / "coupled" / f"{name}.cpp").read_bytes()).hexdigest() == expected
    counts = Counter(0 if b == 0 else 2 if b == 6 else 1 for b in range(7))
    # Rejection of byte 255 leaves exactly 51 representatives of each code.
    singles = Counter(1 + b % 5 for b in range(255))
    weights = [F(counts[0], 7), *(F(counts[1]*singles[i], 7*255) for i in range(1, 6)),
               F(counts[2], 7)]
    assert weights == [F(1, 7)]*7
    return weights


def columns(collider):
    rows = [["repair", a, b, t.left, t.right, t.flux, *(t.collar or (None, None)),
             int(2*t.amplitude)]
            for a, b in product(range(7), repeat=2) for t in repair_terms(a, b)]
    if collider:
        meter = HERE.parents[3] / "coherent_reference/columns.mjs"
        raw = json.loads(subprocess.check_output(["node", meter, collider]))
        assert sorted(rows) == sorted(r for r in raw if r[0] == "repair")
    backward = defaultdict(list)
    for _, a, b, x, y, flux, _, _, twice in rows:
        backward[x, y].append((a, b, flux, F(twice**2, 4)))
    return backward


def preimages(target, order, back, zero):
    """Reverse the sharp comparison. A boundary split fails the retained cut."""
    words = {target: F(1)}
    for _, i, j, outside in reversed(order):
        before = defaultdict(F)
        for word, weight in words.items():
            if j is None:
                load = (0, 1, 1, 1, 1, 1, 2)[word[i]]
                if abs(load - outside) != 2:
                    before[word] += weight
                continue
            for a, b, flux, chance in back[word[i], word[j]]:
                if zero and flux:
                    continue
                w = list(word)
                w[i], w[j] = a, b
                before[tuple(w)] += chance*weight
        words = before
    return words


def run(chart, collider=None):
    path = HERE.parent / "readings.json"
    raw = path.read_bytes()
    data = json.loads(raw)
    assert data["manifest_sha256"] == native.MANIFEST
    order = [(rank, i, j, None) for rank, (i, j) in zip(chart["ranks"], EDGES, strict=True)]
    order += [(rank, i, None, load) for i, _, rank, load in chart["exterior"] if rank]
    order.sort(key=lambda row: row[0])
    weights = prior()
    back = columns(collider)
    changes, odds = {}, {}
    for key, case in data["cases"].items():
        first = list(map(F, case["initial"]))
        last = list(map(F, case["paths"]["return"]["final"]["links"]))
        assert all(x.denominator == 1 for x in first + last)
        changes[key] = [int(y*y - x*x) for x, y in zip(first, last, strict=True)]
        assert sum(changes[key]) == 36*F(case["stationary_work"])
        for mode, label in (("upper", "stocks"), ("vacancy", "vacancy_control")):
            record = odds.setdefault(mode, {})
            targets = []
            for end, field in enumerate((first, last)):
                w = case[label].copy()
                if end:
                    w[0], w[2] = w[2], w[0]
                q = [F(0)]*12
                for x, (i, j) in zip(field, EDGES, strict=True):
                    q[i] += x
                    q[j] -= x
                assert sum(field[:6]) == 0 and q == [CHARGE_THIRDS[a] for a in w]
                targets.append(tuple(w))
            for stage, zero in (("home", None), ("primary", False), ("zero_writes", True)):
                totals = []
                for target in targets:
                    words = {target: F(1)} if zero is None else preimages(target, order, back, zero)
                    if zero:
                        desired = tuple(CHARGE_THIRDS[a] for a in target)
                        assert all(tuple(CHARGE_THIRDS[a] for a in w) == desired for w in words)
                    p = sum(prob*prod(weights[k] for k in w) for w, prob in words.items())
                    totals.append(p*7**12)
                record.setdefault(stage, {})[key] = list(map(str, totals))
    delta = [a-b for a, b in zip(changes["015"], changes["123"], strict=True)]
    assert delta == [4, 4, 0, 2, 2, 0] + [0]*6
    return dict(manifest_sha256=native.MANIFEST, directory_sha256=native.INDEX,
                transfer_sha256=sha256(raw).hexdigest(), sites=data["sites"], chart=chart,
                squared_changes=changes, weights_in_units_of_7_to_minus_12=odds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(source(args.collider), args.collider)
    if args.verify:
        if result != json.loads(OUTPUT.read_bytes()):
            raise ValueError("Changed material odds or source")
        print("Checked signed placements, exterior contacts and primary weights.")
    else:
        print(json.dumps(result, indent=2))
