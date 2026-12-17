"""Two observers' overlapping contact balls and a primary boundary test."""

import json
from collections import Counter, defaultdict

import numpy as np

from ..action import completion, hidden_price
from ..echo import survey
from . import frames, stress
from . import local_exchange as local

TARGETS = (7, 9, 10, 11)


def distances(names):
    """Use first changes at the sender without looking at the primary outcomes."""
    archive = json.loads((survey.HERE / "survey.json").read_bytes())
    assert archive["manifest"] == frames.stream.PIN and archive["sites"] == names
    rows = archive["returns"]
    for _, first, period, _, joint, changed, _, contrast, length in rows:
        assert joint == changed == first + period * length and abs(contrast) > 2.16e-4
    d = survey.infer(rows)
    assert len(rows) == 678 and len(d) == 210
    matrix = [
        [0 if i == j else d[stress.BASE + i, stress.BASE + j] for j in names]
        for i in names
    ]
    assert matrix == archive["distance"]
    return matrix


def masks(n, edges):
    """All connected nonempty subsets of the registered opening."""
    neighbors = [0] * n
    for i, j in edges:
        neighbors[i] |= 1 << j
        neighbors[j] |= 1 << i
    for r in range(1, 1 << n):
        seen = pending = r & -r
        while pending:
            bit = pending & -pending
            new = neighbors[bit.bit_length() - 1] & r & ~seen
            seen |= new
            pending = (pending ^ bit) | new
        if r == seen:
            yield r


def balls(names):
    homes, _ = frames.frames()
    clocks = [homes[n + stress.BASE]["versions"] for n in names]
    readings = distances(names) + list(zip(*clocks, strict=True))
    centers = [str(n) for n in names] + [f"receipt {i}" for i in range(7)]
    radii = defaultdict(list)
    for name, row in zip(centers, readings, strict=True):
        for r in sorted(set(row)):
            subset = sum(1 << i for i, t in enumerate(row) if t <= r)
            radii[subset].append([name, r])
    return radii


def search(panel, data):
    names, edges, _ = panel
    choices = list(masks(len(names), edges))
    radial = balls(names)
    bits = np.array([[(m >> i) & 1 for i in range(len(names))] for m in choices])
    # One column per connected set. Every crossing contributes its inside
    # and outside incident reports to two separate counters.
    cut = np.stack(
        [
            (bits[:, a] * (1 - bits[:, b]), bits[:, b] * (1 - bits[:, a]))
            for a, b in edges
        ]
    ).reshape(32, -1)
    load = np.unique([np.ravel(m) for f, m, _ in data if f[4] == 3], axis=0)
    inner = (load == 1) @ cut
    outer = (load == 1) @ cut[np.arange(32) ^ 1]
    found = []
    counts = {}
    for name, prices in (
        ("inside", inner),
        ("outside", outer),
        ("both", inner + outer),
    ):
        counts[name] = []
        for k in TARGETS:
            a, b = edges[k]
            active = (load[:, 2 * k : 2 * k + 2] == 1).all(axis=1)
            # A positive constant gain works on every reweighting iff
            # the boundary count is constant on each class and drops.
            yes, no = prices[active], prices[~active]
            ok = (
                (bits[:, a] == 1)
                & (bits[:, b] == 1)
                & (np.ptp(yes, axis=0) == 0)
                & (np.ptp(no, axis=0) == 0)
                & (yes[0] < no[0])
            )
            counts[name].append(int(ok.sum()))
            for i in np.flatnonzero(ok):
                r = choices[i]
                if r in radial:
                    found.append(
                        {
                            "rule": name,
                            "contact": k,
                            "origins": radial[r],
                            "homes": [
                                n
                                for n, inside in zip(names, bits[i], strict=True)
                                if inside
                            ],
                            "without": int(no[0, i]),
                            "with": int(yes[0, i]),
                        }
                    )
    return {
        "connected": len(choices),
        "radii_sets": len(radial),
        "connected_radii_sets": len(set(choices) & radial.keys()),
        "load_profiles": len(load),
        "counts": counts,
        "matches": found,
    }


def from_c():
    """Infer contact 10 using the first contact, before any reversal."""
    panels = json.loads(hidden_price.OUT.read_bytes())["panels"]
    [panel] = [p for p in panels if p["contacts"][0] == 10]
    p = completion.detector(1118, 1119, 5, 1, 0)
    count = 0
    with hidden_price.ctx.workprec(128):
        for case in panel["cases"]:
            if not case["profiles"] or case["outward"][0]:
                continue
            g, chi, field = hidden_price.invert(case["C_inputs"], 1e-9)[0]
            assert field == 0
            w = (g**2 + (8 * chi) ** 2).sqrt()
            bound = (g * w.sin() / w) ** 2
            assert p in bound and abs(bound - p) < 1e-6
            count += 1
    assert count
    return count, p


def report():
    panel, data, _, _ = local.register()
    names, edges, _ = panel
    result = search(panel, data)
    [entry] = result["matches"]
    group = entry["homes"]
    cuts = [
        k
        for k, (a, b) in enumerate(edges)
        if (names[a] in group) != (names[b] in group)
    ]
    assert cuts == [5, 6, 9] and entry["contact"] == 10
    early = Counter()
    later = Counter()
    total = 0
    start = local.initial(panel)
    for h, w in data.items():
        f, m, _ = h
        if f[4] != 3:
            continue
        total += 1
        b = sum(m[k].count(1) for k in cuts)
        t = completion.trit((*edges[10], *m[10]), f[10])
        assert b + int(t == 2) == 3
        a, c = edges[10]
        incoming = start.copy()
        for (i, j), e in zip(edges[:10], f[:10], strict=True):
            incoming[i] += e
            incoming[j] -= e
        if t == 2:
            assert (incoming[a], incoming[c], f[10]) == (-3, 1, 0)
        live = local.marks(edges, start, h)[10]
        early[b, t] += w
        later[t, live] += w
    count, p = from_c()
    return {
        "manifest": frames.stream.PIN,
        **result,
        "cuts": cuts,
        "guarded_records": total,
        "boundary_trit_mass": [[b, t, w] for (b, t), w in sorted(early.items())],
        "trit_late_mass": [[t, i, w] for (t, i), w in sorted(later.items())],
        "C_calibrations": count,
        "hit_if_ready": p,
        "hits_per_guarded_start": [p / 4, p / 8],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
