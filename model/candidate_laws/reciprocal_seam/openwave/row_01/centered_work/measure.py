"""Strict formation at the work zero of a separate whole exchange."""

import argparse
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS as Q
from ....particles.standard_model.quark_flavour.measure import columns
from ...row_13.released_field.complete_sphere import Meter, enrollment, require
from ...row_14.sealed_transfer.centres import ledger
from ...row_14.sealed_transfer.measure import INDEX, MANIFEST, chart
from ..settled_exchange.replay import prepared

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
H = F(1, 3)


def center(low, high):
    """Only the two exchange costs, at settings 0 and 2, enter."""
    require(low * high < 0, "No bracketed exchange zero")
    return -2 * low / (high - low)


def contrast(sharp, full):
    return 2 * sum(x**2 for x in sharp) / (len(sharp) * full**2) if full else None


def work(c, electric, magnetic):
    return (
        electric @ electric + magnetic**2 @ c.area - H * (electric @ c.C @ magnetic)
    ) / 18


def trial(c, T, opening, seam, step, detectors):
    """Insert one sharp pulse. Read the whole meter and two disjoint seams."""
    e = opening.copy()
    e[seam] += step
    b = np.full(len(c.area), F())
    expected = c.D @ opening + c.D[:, seam].astype(object) * step
    first = work(c, e, b)
    b -= H * (e @ c.C) / c.area
    e += H * (c.C @ b)
    require(np.array_equal(c.D @ e, expected), "Charge balance after free step")
    last = work(c, e, b)
    owner_sum = ledger(c, T, e[None, :], b[None, :]).sum() / 18
    require(first == last == owner_sum, "Full work and owner accounts disagree")
    # The same oriented seam enters two owners' sums with opposite signs.
    readings = []
    for k in detectors:
        plus, minus = (np.flatnonzero(c.D[:, k] == sign) for sign in (1, -1))
        require(
            len(plus) == len(minus) == 1 and plus[0] < minus[0], "Receiver orientation"
        )
        x, y = (int(c.D[u, k]) * e[k] for u in (plus[0], minus[0]))
        require(x == -y, "Receiver copies disagree")
        readings.append(x)
    return first, readings


def contacts(sphere, pins):
    with np.load(sphere) as z:
        for key, name in (
            ("neighbors", "neighbors.u32"),
            ("reverse", "reverse.u8"),
            ("mouths", "ports.u8"),
            ("primary_rows", "rows.u8"),
            ("electric", "electric.i8"),
        ):
            require(
                sha256(z[key].tobytes()).hexdigest() == pins["material/" + name],
                "Source record changed",
            )
        rows, flux = z["primary_rows"], z["electric"]
        sources = []
        for a, i in zip(*np.where(rows[:, 4:7] == 18), strict=True):
            b, j = int(z["neighbors"][a, i]), int(z["reverse"][a, i])
            rank = int.from_bytes(rows[a, 8 + 2 * i : 10 + 2 * i], "little")
            require(
                z["neighbors"][b, j] == a
                and rows[b, 4 + j] == 24
                and rank == int.from_bytes(rows[b, 8 + 2 * j : 10 + 2 * j], "little")
                and flux[a, i] == -flux[b, j],
                "Unmatched strict contact",
            )
            sources.append(
                dict(
                    rank=rank,
                    owners=[int(a), b],
                    slots=[int(i), j],
                    ports=[int(z["mouths"][a, i]), int(z["mouths"][b, j])],
                    archived_changes=[int(flux[a, i]), int(flux[b, j])],
                )
            )
    require(len(sources) == 3, "Strict population")
    return sorted(sources, key=lambda x: x["rank"])


def gradient_check(c, meter, q, j, delta):
    """Actual gradient opening and hypothetical reflected endpoints."""
    col = c.D[:, j].astype(object)

    def gradient(v):
        g = (v @ meter.exact @ c.D) * F(1, meter.den)
        require(np.array_equal(c.D @ g, v) and not np.any(g @ c.C), "Gradient")
        return g

    g = gradient(q)
    r = gradient(col)[j]
    moved = g.copy()
    moved[j] += delta
    end = gradient(q + col * delta)
    change = (moved @ moved - g @ g) / 18
    floor = (end @ end - g @ g) / 18
    excess = (moved - end) @ (moved - end) / 18
    require(
        change == floor + excess and excess == (1 - r) * delta**2 / 18 and 0 < r < 1,
        "Transverse field on a nonbridge",
    )
    return dict(
        resistance=r,
        opening=g[j],
        full_exchange=change,
        minimum_difference=floor,
        transverse_excess=excess,
    )


def measure(edges, c, T, meter, source, tree, q, native):
    pair = tuple(source["owners"])
    j = edges.index(pair)
    require(np.array_equal(c.D @ tree, q), "Unbalanced tree")
    face = int(np.flatnonzero(c.C[j])[0])
    ring = (c.C[:, face] * c.C[j, face]).astype(object)
    require(not np.any(c.D @ ring) and ring[j] == 1, "Circulation")
    kernel = -(H**2) * (c.C @ (c.C[j] / c.area))
    outside = [k for k, edge in enumerate(edges) if not set(edge).intersection(pair)]
    readers = [
        next(k for k in outside if bool(kernel[k]) == active)
        for active in (True, False)
    ]
    (swap,) = native["exchange"][6][0]
    (idle,) = native["withhold"][6][0]
    pulse = F(swap["changeThirds"])
    quiet = F(idle["changeThirds"])
    require(
        quiet == 0 and pulse != 0 and swap["left"] == 0 and swap["right"] == 6,
        "Parent controls",
    )

    @cache
    def run(setting, step):
        return trial(c, T, tree + ring * setting, j, step, readers)

    bracket = []
    for x in (F(0), F(2)):
        bracket.append(run(x, pulse)[0] - run(x, quiet)[0])
    zero = center(*bracket)
    w0, ref = run(zero, quiet)
    ws, probe = run(zero, pulse)
    require(w0 == ws, "Independent exchange check")
    z = [a - b for a, b in zip(probe, ref, strict=True)]
    require(z[0] and not z[1], "Responsive and blind gateways")

    # The center has already been fixed. Keep coins and orientations separately.
    terms = native["repair"][6][0]
    require(
        len(terms) == 4 and all(abs(t["amplitudeHalves"]) == 1 for t in terms),
        "All strict terms with equal weights",
    )
    shifts = [F(t["changeThirds"]) for t in terms]
    for t, shift in zip(terms, shifts, strict=True):
        require(shift == Q[t["left"]] - Q[6] == -Q[t["right"]], "Opposite changes")

    def compare(steps):
        readings = [run(zero, step) for step in steps]
        costs = [w - w0 for w, _ in readings]
        signals = [[s[i] - ref[i] for _, s in readings] for i in range(2)]
        for i in range(2):
            require(
                signals[i] == [kernel[readers[i]] * x for x in steps],
                "Disjoint pulse response",
            )
        ratios = [contrast(signals[i], z[i]) for i in range(2)]
        require(len(set(costs)) == 1 and ratios[1] is None, "Branch or blind channel")
        return dict(costs=costs, disjoint_changes=signals, ratios=ratios)

    strict = compare(shifts)
    controls = {}
    for name, t in (
        ("equal", F(1, 2)),
        ("quarter", F(1, 4)),
        ("third", F(1, 3)),
        ("opposite", F(-1, 2)),
    ):
        steps = [pulse * (t if s["left"] == 4 else 1 - t) for s in terms]
        control = compare(steps)
        require(
            control["costs"][0] == -t * (1 - t) * pulse**2 / 18, "Alternative price"
        )
        controls[name] = dict(share=t, **control)

    detuned = []
    for x, exchange in zip((F(0), F(2)), bracket, strict=True):
        blank = run(x, quiet)[0]
        costs = [run(x, step)[0] - blank for step in shifts]
        diff = sum(costs) / len(costs) - exchange / 2
        require(diff == strict["costs"][0] and len(set(costs)) == 2, "Bracket check")
        detuned.append(
            dict(setting=x, exchange=exchange, strict=costs, midpoint_difference=diff)
        )

    return dict(
        **source,
        tree_link=tree[j],
        face=face,
        brackets=detuned,
        center=zero,
        opening_link=tree[j] + zero,
        idle_work=w0,
        exchange_work=ws,
        disjoint_edges=[edges[k] for k in readers],
        idle_after_step=ref,
        exchange_changes=z,
        strict=strict,
        altered_response=controls,
        gradient=gradient_check(c, meter, q, j, pulse),
    )


def run(archive=None, ldc=None):
    hashes = {}

    def take(path):
        raw = path.read_bytes()
        hashes[str(path.relative_to(ROOT))] = sha256(raw).hexdigest()
        return raw

    meta = json.loads(take(ROOT / "runs/manifest.json"))
    row = next(r for r in meta["runs"] if r["level"] == 1)
    sphere = ROOT / "runs" / row["archive"]
    take(sphere)
    take(HERE / "DESIGN.md")
    pins = json.loads(take(HERE.parent / "contrast_routing/source.json"))["inputs"]
    require(
        meta["release"] == "20261203-electric-seams-v1"
        and hashes["runs/manifest.json"] == INDEX
        and pins["manifest.json"] == MANIFEST
        and hashes["runs/" + row["archive"]] == row["archive_sha256"],
        "Source identity",
    )
    sources = contacts(sphere, pins)
    full = json.loads(take(ROOT / "openwave/row_14/paired_work/full.json"))
    graph, c, T = chart(sphere, full["chart"])
    edges = sorted(graph.edges)
    if archive:
        require(edges == sorted(enrollment(archive).edges), "Archive graph")
    native = columns(ldc)
    require(
        native["wasm_sha256"] == pins["engine/lss.wasm"]
        and native["reader_sha256"] == pins["electric-field.js"],
        "Kernel pins",
    )
    meter = Meter(graph)
    word, field = prepared()
    third = json.loads(take(HERE.parent / "chiral_response/readings.json"))
    results = []
    for src in sources:
        if src["owners"] == [10, 11]:
            opening = {(a, b): F(x) for a, b, x in third["initial"]}
            tree = np.array([opening.get(edge, F()) for edge in edges])
            q = np.zeros(80, dtype=object)
            q[10] = Q[6]
            for cl, (a, _) in enumerate(third["gates"][2:], start=1):
                q[a] = Q[cl]
        else:
            a, b = src["owners"]
            require((word[a], word[b]) == (6, 0), "Prepared parent and vacancy")
            tree = np.array([F(field.read(*edge)) for edge in edges])
            q = np.array([Q[k] for k in word], dtype=object)
        results.append(measure(edges, c, T, meter, src, tree, q, native))
    return dict(
        release=meta["release"],
        level1_manifest_sha256=MANIFEST,
        hashes=hashes,
        wasm_sha256=native["wasm_sha256"],
        reader_sha256=native["reader_sha256"],
        strict_columns=native["repair"][6][0],
        sources=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(args.archive, args.ldc), indent=2, default=str) + "\n"
    path = HERE / "readings.json"
    if args.write:
        path.write_text(data)
    require(path.read_text() == data, "Saved readings differ")
    print("Verified three strict contacts, whole-field work and remote controls.")
