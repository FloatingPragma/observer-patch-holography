"""Exact paired comparisons on all five enrolled crossings of observer 0's tree ball."""

import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import log, prod
from pathlib import Path

import numpy as np

from ....cycle import panel
from ....receivers import stream
from ...area.aperture import CUT, LABELS, theory, transfer
from ...consensus import response
from ...consensus.native import law

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
N = 8192
PUBLIC = "2609e97e6477ab702a4833f350af304c21492c21132a3592b0d39514e2fad00f"
CENSUS = "2c914ce682555d5fd262c7905fa2f00ccb1dfa4e38ac53160df5ad273b844fd0"
G = (7, 11, 14, 15)


def opening():
    reg, fields, match = response.load()
    census = panel.read(BASE / "stationarity/ceiling.json", CENSUS)
    public = panel.read(BASE / "consensus/public.json", PUBLIC)
    assert reg["sha256"] == stream.PIN == census["manifest"]
    assert fields[match] == tuple(census["observed"])
    # Reconstruct the cut from the preexisting registration.
    near = {1118}
    for _ in range(2):
        near |= {
            k
            for i, (_, a, b) in enumerate(reg["order"])
            if i not in response.OMIT and (a in near or b in near)
            for k in (a, b)
        }
    assert CUT == tuple(
        k
        for k, (_, a, b) in enumerate(reg["order"])
        if k not in response.OMIT and (a in near) != (b in near)
    )
    assert len(near) == 8
    past = []
    for k, (_, a, b) in enumerate(reg["order"]):
        before = {i for i, (_, x, y) in enumerate(reg["order"][:k]) if {x, y} & {a, b}}
        past.append(before.union(*(past[i] for i in before)))
    assert [(i, j) for i, j in combinations(CUT, 2) if i in past[j]] == [(13, 14)]
    return reg, fields, match, census, public


def select(row, which=CUT):
    return tuple(row[k] for k in which)


def flags(f):
    return tuple(int(t != 0) for t in f)


def eligible(load):
    l7, l11, _l13, l14, l15 = load
    return l7 == "21" and l11 == "12" and l14 == "21" and l15 != "11"


def record_table(source):
    reg, fields, _, census, public = source
    visible = Counter()
    atoms = defaultdict(list)
    simultaneous = Counter()
    for group, f, (_, p) in zip(public, fields, census["words"], strict=True):
        assert sum(v[1] for v in group.values()) == p
        for tape, weight, *_ in group.values():
            load = tuple(tape[2 * k : 2 * k + 2] for k in range(16))
            # Eligibility uses the opening and previous transfers, before looking
            # at the current change. The paired decoder needs only the five loads.
            q = dict(
                zip(reg["sites"], [law.Q[a] for a in census["labels"]], strict=True)
            )
            R = []
            for (a, b), (_, i, j), t in zip(load, reg["order"], f, strict=True):
                arm = abs(int(a) - int(b))
                ok = arm == 2 or (arm == 1 and q[i] != q[j])
                assert ok or t == 0
                R.append(ok)
                q[i] += t
                q[j] -= t
            word = select(f)
            loads = select(load)
            assert (R[7], R[11], R[14], R[15]) == (
                loads[0] == "21",
                loads[1] == "12",
                loads[3] == "21",
                loads[4] != "11",
            )
            visible[word, loads] += weight
            atoms[word].append(weight)
            if all(select(R)):
                simultaneous[flags(word)] += weight
    assert len(visible) == 455 and sum(visible.values()) == N
    assert sum(map(len, atoms.values())) == 1150
    assert len(simultaneous) == 16 and set(simultaneous.values()) == {6}
    return visible, atoms, simultaneous


def pass_gate(a, b, signed):
    f, l = a
    g, t = b
    if not (eligible(l) and eligible(t)) or bool(f[2]) == bool(g[2]):
        return False
    if not signed:
        return True
    if (not f[4] and l[4] != "01") or (not g[4] and t[4] != "01"):
        return False
    quiet13 = f if not f[2] else g
    return quiet13[4] >= 0 or bool(f[0]) != bool(g[0])


def pair(rows, signed):
    mass = Counter()
    single = Counter()
    paired = Counter()
    no7 = Counter()
    for rec, w in rows.items():
        f, l = rec
        y = f if signed else flags(f)
        mass[y] += w
        if not eligible(l) or (signed and not (f[4] or l[4] == "01")):
            continue
        single[y] += w
        for aux, v in rows.items():
            g, t = aux
            if pass_gate(rec, aux, signed):
                paired[y] += w * v
            if signed and pass_gate(rec, aux, False) and (g[4] or t[4] == "01"):
                no7[y] += w * v
    assert mass.keys() == single.keys() == paired.keys()
    want = 512 if signed else 3840
    assert set(paired.values()) == {want}
    mu = {y: Fraction(paired[y], N * mass[y]) for y in mass}
    inverse = sum(1 / t for t in mu.values())
    # Reconstruct the rim distribution from the detector's conditional probabilities.
    assert all(1 / (inverse * t) == Fraction(mass[y], N) for y, t in mu.items())
    if signed:
        assert Counter(single.values()) == {16: 16, 8: 16, 2: 32}
        assert Counter(no7.values()) == {512: 16, 1024: 16, 768: 32}
    else:
        assert all(v == (6 if y[2] else 40) for y, v in single.items())
    out = {
        "support": len(mass),
        "tangent_dimension": len(mass) - 1,
        "transfer_checks": len(mass) * (len(mass) - 1) // 2,
        "joint_per_word": str(Fraction(want, N * N)),
        "acceptance": str(Fraction(len(mass) * want, N * N)),
        "entropy_nats": round(sum(v / N * log(N / v) for v in mass.values()), 13),
        "missing_7_test": sorted(set(no7.values())),
        "columns": [
            "word",
            "mass /8192",
            "first filter /8192",
            "joint /8192²",
            "conditional pass",
        ],
        "rows": [
            [list(y), mass[y], single[y], paired[y], str(mu[y])] for y in sorted(mass)
        ],
    }
    for x, y in combinations(mass, 2):
        assert mu[y] / mu[x] == Fraction(mass[x], mass[y])
    return mass, out


def controls(source, b, s, atoms):
    _, fields, _, census, _ = source
    assert len(b) == 32 and len(s) == 64
    assert sorted(b) == list(product(range(2), repeat=5))
    # Change the joint law along parity, preserving every four-flag marginal.
    ratio = Fraction(
        prod(v for k, v in b.items() if sum(k) % 2 == 0),
        prod(v for k, v in b.items() if sum(k) % 2 == 1),
    )
    assert ratio != 1
    assert all(
        sum((-1) ** sum(k) for k in b if k[:j] + k[j + 1 :] == x) == 0
        for j in range(5)
        for x in product(range(2), repeat=4)
    )
    hs = 0
    for i in range(5):
        p = sum(v for k, v in b.items() if k[i]) / N
        hs -= p * log(p) + (1 - p) * log(1 - p)
    keys = [(x, y, -4, 4, -3) for x, y in product((0, 4), (0, -3))]
    square = [s[k] for k in keys]
    assert square == [48, 8, 22, 2]
    ids = [375, 366, 425, 416]
    assert (
        len(
            {tuple(v for j, v in enumerate(fields[i]) if j not in (7, 11)) for i in ids}
        )
        == 1
    )
    assert [select(fields[i], (7, 11)) for i in ids] == [k[:2] for k in keys]
    full = [census["words"][i][1] for i in ids]
    assert full == [24, 16, 16, 8]
    low = (4, -3, -4, 0, -3)
    high = (0, -3, 0, 0, -3)
    assert sum(atoms[low]) == 2 and min(atoms[high]) == 4
    return {
        "sum_single_entropies": round(hs, 13),
        "flag_parity_ratio": str(ratio),
        "flag_parity_derivative": -log(ratio),
        "signed_square": [list(k) for k in keys],
        "signed_weights": square,
        "signed_entropy_derivative": log(11 / 6),
        "fixed_other_links": ids,
        "fixed_other_weights": full,
        "conditional_entropy_derivative": log(4 / 3),
        "public_atoms": [[list(k), atoms[k]] for k in [low, high]],
    }


def transmission(source, ids):
    reg, fields, *_ = source
    tree = response.tree(reg)
    inside = [
        i
        for i, k in enumerate(reg["sites"])
        if k in (785, 790, 1106, 1107, 1113, 1117, 1118, 1119)
    ]
    outside = sorted(set(range(15)) - set(inside))
    table = {}
    for j in LABELS:
        totals = []
        for i in ids:
            u = transfer(tree, fields[i], j)
            total = float(np.sum(abs(u[np.ix_(inside, outside)]) ** 2))
            assert abs(total - theory(fields[i], j)[0]) < 1e-12
            totals.append(total)
        a, b, c, d = totals
        assert abs(a - b - c + d) < 1e-12
        table[str(j)] = [round(t, 12) for t in totals]
    return table


def compare():
    source = opening()
    reg, fields, match, _, _ = source
    visible, atoms, all5 = record_table(source)
    lo = [w for (f, l), w in visible.items() if flags(f) == (1, 1, 1, 1, 1)]
    hi = [w for (f, l), w in visible.items() if flags(f) == (1, 1, 0, 1, 1)]
    assert sum(lo) == 6 < min(hi) == 8
    binary, B = pair(visible, False)
    signed, S = pair(visible, True)
    return {
        "manifest": stream.PIN,
        "flag_single_copy_atoms": {"11111": sorted(lo), "11011": sorted(hi)},
        "fixed_other_transmission": transmission(source, [375, 366, 425, 416]),
        "public": PUBLIC,
        "census": CENSUS,
        "normalization": N,
        "cut": list(CUT),
        "contacts": [list(reg["order"][k][1:]) for k in CUT],
        "archive_index": match,
        "archive_rim": list(select(fields[match])),
        "public_histories": sum(map(len, atoms.values())),
        "rim_reports": len(visible),
        "all_eligible_support": len(all5),
        "flags": B,
        "signed": S,
        "control": controls(source, binary, signed, atoms),
    }


if __name__ == "__main__":
    out = compare()
    (HERE / "proof.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out["control"])
