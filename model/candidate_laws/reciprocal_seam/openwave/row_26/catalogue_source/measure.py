"""Read the energy carried by a certified projection, with overlap accounting."""

import argparse
from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import json
from math import acos, cos, exp, gcd, log, sqrt
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np
from scipy.special import j0

from ...receipts import matches
from ....electric import sharp_readings
from ....particles.observer_census.replay import ARCHIVE, PIN, RUN, RELEASE, SOURCE
from .route import drive

HERE = Path(__file__).resolve().parent
CAT = HERE.parents[2] / "particles/observer_census/free_field"
LDC = HERE.parents[6] / "large-defect-collider/docs/LSS"
KAPPA = 18


def source_data():
    receipt = json.loads((CAT / "rest_term/readings.json").read_bytes())
    assert receipt["manifest_sha256"] == PIN
    raw = (CAT / "pairs.json").read_bytes()
    assert sha256(raw).hexdigest() == receipt["pairs_sha256"]

    def unpack(name):
        buf = gzip.decompress((CAT / "rest_term" / (name + ".json.gz")).read_bytes())
        assert sha256(buf).hexdigest() == receipt[name + "_uncompressed_sha256"]
        return json.loads(buf)

    return json.loads(raw), unpack("patches"), unpack("records")


def energy(X, Y, lam, N):
    return (Q(X * X, lam) + Y * Y - Q(X * Y, 3)) / (2 * KAPPA * N)


def adjacent(x, y, lam, N):
    return energy(x, Q(x, 3) + Q(3 * (y - x), lam), lam, N)


def inventory(data=None):
    pairs, patches, records = source_data() if data is None else data
    graph = nx.Graph(r[:2] for r in pairs)
    cells = {a: sorted(c) for c in nx.connected_components(graph) for a in c}
    corners = {r[j]: r[4 + j] for r in pairs for j in (0, 1)}
    rows = []
    spectra = Counter()
    naive = Q(0)
    held = 0
    for row, p, r in zip(pairs, patches, records, strict=True):
        a, b, lam, shared, ka, kb, X, _, edges = row
        assert p["complete"] and p["ids"][:2] == [a, b]
        assert p["corners"][:2] == [ka, kb] and corners[a] == ka and corners[b] == kb
        u = [kb // gcd(ka, kb), -ka // gcd(ka, kb)]

        def z(i):
            return u[i] if i in (0, 1) else 0

        # No unknown face touches the support. This verifies the
        # generalized eigenvector on every allowed exterior completion.
        balance = Counter()
        weights = []
        for i, j in zip(p["left"], p["right"], strict=True):
            w = z(i) - z(j)
            if w:
                assert i in (0, 1) and j >= 0
                weights.append(w)
                balance[i] += w
                balance[j] -= w
        assert all(6 * balance[i] == lam * k * z(i) for i, k in enumerate(p["corners"]))
        assert weights == [e[7] for e in edges]
        assert sum(e[6] * e[7] for e in edges) == X
        assert p["e"][: len(weights)] == [e[6] for e in edges]
        N = Q(ka * u[0] ** 2 + kb * u[1] ** 2, 6)
        assert N.denominator == 1 and sum(w * w for w in weights) == lam * N
        value = energy(X, 0, lam, N)
        for shot, series in r["shots"]:
            trace = list(map(Q, series))
            assert trace[0] == dict((k, x) for x, k in row[7])[shot]
            if shot == 0:
                assert trace[0] == X
            for x, y in zip(trace, trace[1:]):
                assert adjacent(x, y, lam, N) == energy(trace[0], 0, lam, N)
                held += 1
        group = cells[a]
        assert (
            len(group) in (2, 3)
            and graph.subgraph(group).number_of_edges()
            == len(group) * (len(group) - 1) // 2
        )
        split = value * Q(ka + kb, sum(corners[v] for v in group))
        spectra[str(lam)] += split
        naive += value
        rows.append(
            dict(
                face=[a, b],
                u=u,
                lam=lam,
                X=X,
                N=int(N),
                energy=str(value),
                effective=str(split),
                group=group,
            )
        )
    active = graph.edge_subgraph([tuple(z["face"]) for z in rows if z["X"]])
    summary = dict(
        pairs=len(rows),
        nonzero=sum(bool(z["X"]) for z in rows),
        groups=nx.number_connected_components(graph),
        rank=len(graph) - nx.number_connected_components(graph),
        active_groups=nx.number_connected_components(active),
        active_rank=len(active) - nx.number_connected_components(active),
        adjacent_checks=held,
        energy=str(sum(spectra.values())),
        naive=str(naive),
        by_lambda={k: str(v) for k, v in sorted(spectra.items())},
    )
    return summary, rows


COPIES = 2**38
SEED = 20261212


def infer(counts, N):
    """Only the three observed transfer counts, N and common units."""
    eps = sqrt(log(2 * 10 / 0.01) / (2 * COPIES))
    y = [k / COPIES for k in counts[:3]]

    def angle(v, b):
        assert 0 < (1 - 2 * v) / (1 - 2 * b) < 1
        return acos((1 - 2 * v) / (1 - 2 * b))

    (a, b), (c, d) = [
        (angle(v - eps, y[0] + eps), angle(v + eps, y[0] - eps)) for v in y[1:]
    ]
    low, high = 9 * (2 - d / a), 9 * (2 - c / b)
    assert 0 < low <= high < 36

    def limits(x, y):
        return [round(x - 1e-10, 10), round(y + 1e-10, 10)]

    return dict(
        angle1=limits(a, b),
        angle2=limits(c, d),
        lam=limits(low, high),
        abs_X=limits(KAPPA * a / 2, KAPPA * b / 2),
        energy=limits(KAPPA * a * a / (8 * high * N), KAPPA * b * b / (8 * low * N)),
        radians_per_record=limits(acos(1 - low / 18), acos(1 - high / 18)),
    )


def sharp_copy(patch, seed, shot):
    """Independent sharp opening on exactly these local service histories."""

    def read(a, slot, b, before, strict):
        charges = (-3, 0) if strict else (before,)
        seam = dict(
            peer=b,
            slot=slot,
            outward_flux=[dict(flux_change=x - before) for x in charges],
        )
        local = dict(observer=a, unit="e/3", seams=[seam])
        return sharp_readings(local, seed, shot)["seams"][0]["outward_flux_change"]

    values = []
    for tap, q in zip(patch["taps"], patch["before"], strict=True):
        a, i, _, b, j, _, _, _, strict = tap
        value = read(a, i, b, q, strict)
        if strict:
            assert value == -read(b, j, a, -3 - q, strict)
        values.append(value)
    return values


def receipt(z, run, control, rng):
    lam, N, x = z["lam"], z["N"], z["X"]
    y = Q(0)
    omega = sqrt(lam * (1 - lam / 36))
    visibility = exp(-9 * lam * N / (KAPPA * omega))
    records = []
    counts = []
    for r in run["lines"]:
        n = r["n"]
        # Independent Collider magnetic quadrature, work of paired
        # perturbations and full-minus-orthogonal field quadratic.
        assert Q(r["phase_reading"]) == y
        total, mode, other = [Q(r[k]) for k in ("reference", "mode", "residual")]
        assert mode + other == total and mode / (2 * KAPPA) == energy(x, y, lam, N)
        work = [(Q(t) - total) / (2 * KAPPA) for t in r["work"]]
        assert work[0] - work[1] == (6 * x - lam * y) / KAPPA
        assert sum(work) == Q(9 * lam * N, KAPPA)
        probability = (1 - visibility * cos(6 * float(y) / KAPPA)) / 2
        if n < 5:
            counts.append(int(rng.binomial(COPIES, probability)))
        records.append(
            dict(
                n=n,
                X=str(x),
                Y=str(y),
                work=list(map(str, work)),
                lower_transfer=round(probability, 12),
                outer_seams=r["outside"],
            )
        )
        y -= Q(x, 3)
        x = x + lam * y / 3
    recovered = infer(counts, N)
    for key, v in (
        ("lam", lam),
        ("energy", float(Q(z["energy"]))),
        ("abs_X", abs(z["X"])),
    ):
        assert recovered[key][0] < v < recovered[key][1]
    assert recovered["lam"][1] - recovered["lam"][0] < 0.5
    # The next unwrapped ratios follow from the recovered eigenvalue
    # class. No subsequent count enters the inverse.
    (rate,) = [j for j in (6, 7) if recovered["lam"][0] < j < recovered["lam"][1]]
    (size,) = [j for j in (0, 3) if recovered["abs_X"][0] < j < recovered["abs_X"][1]]
    assert rate == lam and size == abs(z["X"])
    vis = exp(-9 * rate * N / (KAPPA * sqrt(rate * (1 - rate / 36))))
    k = 2 - Q(rate, 9)
    for t, v in zip((k * k - 1, k**3 - 2 * k), counts[3:], strict=True):
        forecast = (1 - vis * cos(float(t) * 2 * size / KAPPA)) / 2
        assert abs(v / COPIES - forecast) < sqrt(log(2 * 10 / 0.01) / (2 * COPIES))
    return dict(
        **z,
        formed=control["formed"],
        bookings=control["bookings"],
        outside_control=run["witness"],
        visibility=round(visibility, 12),
        random_phase_transfer=round(
            (1 - visibility * j0(6 * abs(z["X"]) / (KAPPA * omega))) / 2, 12
        ),
        direct=records,
        counts=counts,
        recovered=recovered,
    )


def measure(archive=ARCHIVE, ldc=LDC):
    manifest = (archive / RUN / "manifest.json").read_bytes()
    metadata = json.loads(manifest)
    assert (
        sha256(manifest).hexdigest() == PIN
        and metadata["release"] == RELEASE
        and metadata["electric_kernel_sha256"]
        == sha256(SOURCE.read_bytes()).hexdigest()
    )
    engine = ldc / "sphere-field.js"
    meta = json.loads((CAT / "rest_term/readings.json").read_bytes())
    assert sha256(engine.read_bytes()).hexdigest() == meta["engine_sha256"]
    for source, copy in (
        ("pairs.json", "pairs.json"),
        ("rest_term/readings.json", "rest.json"),
    ):
        assert (CAT / source).read_bytes() == (
            ldc / "data/observer-readings" / copy
        ).read_bytes()
    data = source_data()
    summary, rows = inventory(data)
    tests = []
    arms = []
    for z, pair, patch in zip(rows, *data[:2], strict=True):
        if z["face"] in ([38077, 38078], [77348, 77458]):
            assert pair[7] == [[-3, 0], [0, 2]]
            circuit = drive(patch, pair)
            arms.append((z, circuit))
            shot = 5 if z["face"][0] == 38077 else 14
            assert sharp_copy(patch, metadata["seed"], 0) == patch["e"]
            sharp = sharp_copy(patch, metadata["seed"], shot)
            tests.append(
                dict(**z, patch=patch, drive=circuit["drive"], shot=shot, sharp=sharp)
            )
    direct = json.loads(
        subprocess.check_output(
            ["node", str(HERE / "clock.mjs"), str(engine)],
            input=json.dumps(tests),
            text=True,
        )
    )
    rng = np.random.default_rng(SEED)
    examples = [receipt(z, a, c, rng) for (z, c), a in zip(arms, direct, strict=True)]
    return dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=PIN,
        hashes={k: v for k, v in meta.items() if "sha256" in k},
        summary=summary,
        trials_per_setting=COPIES,
        seed=SEED,
        examples=examples,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--ldc", type=Path, default=LDC)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable the finite checks.")
    answer = measure(args.archive, args.ldc)
    if args.verify:
        assert matches(HERE / "readings.json", answer)
        print("Verified overlap energies, Collider pulses and material clocks.")
    else:
        print(json.dumps(answer, indent=2, allow_nan=False))
