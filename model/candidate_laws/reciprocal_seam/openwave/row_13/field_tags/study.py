"""Which part of a three-group record reaches a distant pair?"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import argparse
import json
import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ...row_04.local_flight import local as loc
from ...row_12.production_current.measure import colour_arms
from ..released_field.complete_sphere import Meter
from ..sharp_floor.source import prepare

HERE = Path(__file__).resolve().parent
BIRTH = ((32, 70), (17, 19))
TIPS = (33, 35, 14, 15, 29, 31)
WEAK = (32, 17, 70, 19)


def census(g):
    """Forced two-service pilot in DESIGN.md, retaining the actual enrolment."""
    d = nx.floyd_warshall_numpy(g, nodelist=range(80)).astype(int)
    t = np.array(
        sorted(
            {tuple(sorted((u, v, w))) for u in g for v in g[u] for w in g[u] if v < w}
        )
    )
    gap = d[t[:, None, :, None], t[None, :, None, :]].min((2, 3))
    a, b, c = gap[:, :, None], gap[:, None, :], gap[None, :, :]
    i, j, k = np.where(
        ((a == 1).astype(int) + (b == 1) + (c == 1) >= 2) & (a * b * c > 0)
    )
    blocks = t[np.stack([i, j, k], axis=1)[i < j]].reshape(-1, 9)
    degree = (d == 1).sum(axis=1)
    open_count = degree[blocks] - (d[blocks[:, :, None], blocks[:, None, :]] == 1).sum(
        axis=2
    )
    br = set(nx.bridges(g))
    br |= {(b, a) for a, b in br}
    cases = []
    for i, j, k in product(range(3), range(3, 6), range(6, 9)):
        for x, y in [(i, j), (j, i)]:
            ids = np.where(
                (d[blocks[:, x], blocks[:, k]] == 1)
                & (open_count[:, x] == 0)
                & (open_count[:, y] == 1)
                & (open_count[:, k] == 0)
            )[0]
            exterior = d[blocks[ids, y]] == 1
            exterior[np.arange(len(ids))[:, None], blocks[ids]] = False
            u, p = np.where(exterior)
            rows = ids[u]
            h = blocks[rows]
            for hh, pp in zip(h, p):
                a, b, z = map(int, hh[[x, y, k]])
                cc = set(hh) - {a, b, z}
                if (
                    set(g[a]) - cc - {b} != {z}
                    or set(g[b]) - cc - {a} != {pp}
                    or not set(g[z]) <= cc | {a, b}
                ):
                    continue
                key = tuple(sorted((a, b))) + tuple(sorted(cc))
                cases.append(
                    [
                        a,
                        b,
                        z,
                        int(pp),
                        key,
                        tuple(
                            [int(hh[v])]
                            + sorted(
                                int(q)
                                for q in hh[3 * (v // 3) : 3 * (v // 3) + 3]
                                if q != hh[v]
                            )
                            for v in (x, y, k)
                        ),
                    ]
                )
    assert any(z[:4] == [32, 17, 70, 19] for z in cases)
    return {
        "assignments": len(cases),
        "distinct_inputs": len({z[4] for z in cases}),
        "bridge_outside": sum((b, p) in br for a, b, z, p, *_ in cases),
        "bridge_inside": sum((a, z) in br for a, b, z, p, *_ in cases),
    }


def odd(amps, order):
    cross = sum(v * amps.get(tuple(w[i] for i in order), 0) for w, v in amps.items())
    return str((1 - F(int(cross), len(amps))) / 2)


def identify(g, amps):
    rates = []
    pairs = []
    for i, j in combinations(range(6), 2):
        perm = list(range(6))
        perm[i], perm[j] = j, i
        rate = odd(amps, perm)
        rates.append([TIPS[i], TIPS[j], rate])
        if rate == "1":
            pairs.append([TIPS[i], TIPS[j]])
    assert len(pairs) == 3
    candidates = []
    for a, b, c, p in permutations(WEAK):
        groups = [[i, *pair] for i, pair in zip((a, b, c), pairs, strict=True)]
        if all(nx.is_connected(g.subgraph(t)) for t in groups) and nx.is_connected(
            g.subgraph(sum(groups, []))
        ):
            candidates.append((groups, p))
    assert len(candidates) == 1
    groups, p = candidates[0]
    assert [t[0] for t in groups] + [p] == list(WEAK)
    block = [odd(amps, perm) for perm in ((2, 3, 0, 1, 4, 5), (0, 1, 4, 5, 2, 3))]
    assert block == ["1", "1"]
    return {
        "pair_odds": rates,
        "block_odds": block,
        "groups": groups,
        "probe": p,
        "all_red_odd": odd({(1,) * 6: 1}, (1, 0, 2, 3, 4, 5)),
    }


def services(t, D, initial, m):
    colours = colour_arms()[0]
    reports = {}
    signs = {}
    counts = Counter()
    for order in permutations(BIRTH):
        for word, sign in colours.items():
            x = [0] * 80
            for a, v in zip(TIPS, word, strict=True):
                x[a] = v
            x[32] = x[17] = 6
            assert {(u, v) for u, v in t.seams if {x[u], x[v]} == {0, 6}} == set(BIRTH)
            for terms in product(*(repair_terms(x[u], x[v]) for u, v in order)):
                y = x.copy()
                currents = initial.copy()
                wt = int(sign)
                flags = {}
                for (u, v), term in zip(order, terms, strict=True):
                    y[u], y[v] = term.left, term.right
                    wt *= int(2 * term.amplitude)
                    flags[u] = term.collar
                    currents[t.seams.index((u, v))] += term.flux * m.den
                assert tuple(y[a] for a in TIPS) == word and abs(wt) == 1
                key = "".join("L" if y[i] == 5 else "U" for i in (32, 17))
                counts[key] += 1
                tag = order, key, tuple(sorted(flags.items()))
                signs.setdefault(tag, {})[word] = wt
                q = tuple(Q[a] for a in y)
                assert list(D @ currents) == [a * m.den for a in q]
                assert set(i for i, a in enumerate(y) if a) == set(TIPS + WEAK)
                assert set(y) <= set(range(6))
                if key not in reports:
                    reports[key] = (q, currents)
                assert reports[key][0] == q and np.array_equal(
                    reports[key][1], currents
                )
    assert len(signs) == 32 and all(n == 384 for n in counts.values())
    for table in signs.values():
        assert len(table) == 48
        assert len({w * colours[k] for k, w in table.items()}) == 1
    return reports, counts, identify(nx.Graph(t.seams), colours)


def pulse(t, C, a):
    # Propagate the earlier kick by the exact area step, independent of source inversion.
    i, j = [t.seams.index(edge) for edge in BIRTH]
    receiver = t.seams.index(loc.PAIR)
    assert not C[j].any() and C[i].any()
    areas = np.array([F(round(x * 6), 6) for x in a], object)
    e = np.zeros(len(t.seams), object)
    e[i] = F(3)
    phi = np.zeros(len(a), object)
    trace = []
    for _ in range(66):
        trace.append(e[receiver])
        phi -= F(1, 3) * (C.T @ e)
        e += F(1, 3) * (C @ (phi / areas))
    first = next(k for k, x in enumerate(trace) if x)
    age = max(range(65), key=lambda k: abs(trace[k]))
    # The clock counts are chosen on the deterministic response, not on noisy reports.
    field = loc.Field(C, a, t.seams, 1)
    variance = float(np.sum(abs(field.field[receiver]) ** 2))
    half = float(abs(trace[age])) / 2
    from math import ceil, erf, sqrt

    return {
        "station": loc.PAIR,
        "first": first,
        "first_change": str(trace[first]),
        "count": age,
        "change": float(trace[age]),
        "hold": float(trace[65]),
        "means": [round(float(x), 14) for x in trace],
        "variance": variance,
        "single_shot": (1 + erf(half / sqrt(2 * variance))) / 2,
        "copies_per_class": ceil(400 * variance / half**2),
        "bridge_response": 0,
    }


def price(t, m, D, reports, groups):
    den = 18 * m.den**2
    costs = {}
    for key, (q, e) in sorted(reports.items()):
        gradient = D.T @ (m.exact @ np.array(q, object))
        assert not (D @ (e - gradient)).any()
        cuts = [sum(q[i] for i in arm) for arm in groups]
        assert sum(cuts) == -q[19]
        raw = int(e @ e)
        steady = int(gradient @ gradient)
        assert raw - steady == int((e - gradient) @ (e - gradient))
        changes = []
        for k, (u, v) in enumerate(t.seams):
            delta = q[v] - q[u]
            if delta:
                changes.append((int(delta * (delta * m.den + 2 * e[k])), u, v))
        lo = min(changes)
        costs[key] = {
            "cuts": cuts,
            "companion": q[19],
            "probability": "1/4",
            "work": raw / den,
            "stationary": steady / den,
            "radiation": (raw - steady) / den,
            "exact": str(F(raw, den)),
            "first_minimum": lo[0] / (18 * m.den),
            "edge": list(lo[1:]),
        }
    for u in ("L", "U"):
        a, b = reports[u + "L"][1], reports[u + "U"][1]
        assert list(np.flatnonzero(b - a)) == [t.seams.index((17, 19))]
        assert F(int(b @ b - a @ a), den) == F(1, 2)
    return costs


def release_path(t, regs):
    # Sign lower at 19 fixed. The first swap frees work, the second leaves 33 isolated.
    q, e = regs["LU"]
    m = Meter(nx.Graph(t.seams))
    x = [0] * 80
    for i in TIPS:
        x[i] = 1
    for i in WEAK:
        x[i] = 5 if q[i] == -3 else 4
    f = e.copy()
    parts = []
    g = nx.Graph(t.seams)
    for u, v in [(17, 29), (33, 74)]:
        op = swap_term(x[u], x[v])
        x[u], x[v] = op.left, op.right
        f[t.seams.index((u, v))] += op.flux * m.den
        core = [j for j, v in enumerate(x) if v and j != 19]
        parts.append(
            [
                nx.number_connected_components(g.subgraph(core)),
                float((f @ f - e @ e) / (18 * m.den**2)),
            ]
        )
    assert parts[-1][0] > 1 and max(v for _, v in parts) < 0
    return {"path": [[17, 29], [33, 74]], "parts_and_excess": parts}


def herald():
    # Each supplied colour has an independent three-level reference.
    words = colour_arms()[0]
    norm = sum(int(v) ** 2 for v in words.values())
    assert norm == 48
    d = 3**6
    p = sum(F(int(a) ** 2, d * norm) for a in words.values())
    assert p == F(1, d)
    return {
        "total": d,
        "overlap": str(p),
        "per_pattern": str(p / 4),
        "failed": str(1 - p),
    }


def bridge(t, c, a):
    """No transverse kick on this contact. Compare coherent and recorded location."""
    f = loc.Field(c, a, t.seams, 1)
    k = t.seams.index(BIRTH[1])
    assert np.linalg.norm(f.write[:, k]) < 1e-13
    rate = F(1, 2) / 6

    def report(angle):
        z = np.exp(-1j * angle)
        return [round(float((1 + z.real) / 2), 14), round(float((1 + z.imag) / 2), 14)]

    return {
        "radians": str(rate),
        "waits": [1, 38, 75],
        "both_masks": [report(float(n * rate)) for n in (1, 38, 75)],
        "marked": [0.5, 0.5],
        "opposite_linear_phase": report(-float(rate)),
    }


def run(mounted=False, collider=False):
    from .isolation.audit import run as audit
    from .control.study import run as control

    t, c, a, div, _, sha = loc.src.chart(1, mounted)
    C = c.toarray().astype(int)
    D = div.toarray().astype(int)
    g = nx.Graph(t.seams)
    m = Meter(g)
    if collider:
        from ....particles.standard_model.quark_flavour import measure

        source = measure.columns(HERE.parents[6] / "large-defect-collider")
        assert (
            source["wasm_sha256"] == prepare.WASM
            and source["reader_sha256"] == prepare.READER
        )
    q = np.zeros(80, object)
    q[list(TIPS)] = 1
    q[[32, 17]] = -3
    f = D.T @ (m.exact @ q)
    assert not (C.T @ f).any() and np.array_equal(D @ f, m.den * q)
    reports, counts, roles = services(t, D, f, m)
    isolation = audit(mounted)
    assert (
        isolation["manifest_sha256"] == loc.src.PINS[0]
        and isolation["archive_sha256"] == sha
    )
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": loc.src.PINS[0],
        "archive_sha256": sha,
        "wasm_sha256": prepare.WASM,
        "reader_sha256": prepare.READER,
        "design": census(g),
        "services": BIRTH,
        "counts": counts,
        "tags": roles,
        "reference": herald(),
        "branches": price(t, m, D, reports, roles["groups"]),
        "detector": pulse(t, C, a),
        "positive_exit": release_path(t, reports),
        "bridge": bridge(t, c.toarray(), a),
        "isolation": isolation,
        "control": control(mounted),
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mounted", action="store_true")
    ap.add_argument("--collider", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    out = (
        json.dumps(run(args.mounted, args.collider), indent=2, ensure_ascii=False)
        + "\n"
    )
    receipt = HERE / "result.json"
    if args.write:
        receipt.write_text(out)
    assert receipt.read_text() == out
    print("Both orders, four branches, released field and separation controls agree.")
