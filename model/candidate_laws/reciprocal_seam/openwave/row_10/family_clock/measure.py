"""Receiver clocks for a transported neutral stock on three enrolled Level 1 mouth triples."""

import argparse
from hashlib import sha256
import json
from math import acos, asin, ceil, cos, floor, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...premises.family_label import collar_exchange as collar
from ...row_02.charged_recoil_grating.measure import compare

HERE = Path(__file__).resolve().parent
SHOTS = 1 << 25
T = 1.2
LOG = log(200 / 0.01)
MOUNT = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level1/manifest.json"
)


def read(label, probability, shots=SHOTS):
    p = round(float(np.clip(probability, 0, 1)), 12)
    rng = np.random.default_rng(
        int.from_bytes(sha256(label.encode()).digest()[:16], "big")
    )
    n = int(rng.binomial(shots, p))
    d = sqrt(LOG / (2 * shots)) + 1e-12
    return n, [max(0, n / shots - d), min(1, n / shots + d)]


def bounds(x, y, sign):
    return [
        min(a + sign * b for a in x for b in y),
        max(a + sign * b for a in x for b in y),
    ]


def div(a, b):
    assert min(b) > 0
    z = [x / y for x in a for y in b]
    return [min(z), max(z)]


def product(a, b):
    z = [x * y for x in a for y in b]
    return [min(z), max(z)]


def cos_range(x):
    lo, hi = x
    z = [cos(lo), cos(hi)] + [
        (-1) ** k for k in range(ceil(lo / pi), floor(hi / pi) + 1)
    ]
    return [min(z), max(z)]


def agrees(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def spectrum(mouths, values):
    h = collar.generator(1, [(m, 12 + k) for k, m in enumerate(mouths)], held=3) / 2
    e, U = np.linalg.eigh(h)
    # Select the previously surveyed band lines by total projected weight.
    sub = U[:12].T @ values
    ind = sorted(np.argsort((sub**2).sum(axis=1))[-3:])
    un = np.ones(12) / sqrt(12)
    ref = int(np.argmax((U[:12].T @ un) ** 2))
    assert 40.5 < e[ref] < 40.7 and min(e[ind]) > 41.2 and max(e[ind]) < 42.5
    lines = []
    for i in ind:
        if len(lines) and abs(e[i] - lines[-1][0]) < 1e-7:
            continue
        group = U[:, abs(e - e[i]) < 1e-7]
        lines.append((float(e[i]), group @ group.T))
    return h, float(e[ref]), np.outer(U[:, ref], U[:, ref]), lines


def fit(means, clock):
    p0, p1, p2 = means[:3]
    den = bounds(p0, p1, -1)
    ratio = div(bounds(p0, p2, -1), den)
    cs = [x / 2 - 1 for x in ratio]
    assert -1 < cs[0] < cs[1] < 1
    angle = [acos(cs[1]), acos(cs[0])]
    gap = div(angle, clock)
    contrast = div(den, [1 - cs[1], 1 - cs[0]])
    return dict(origin=p0, gap=gap, contrast=contrast)


def forecast(fit, clock):
    phase = product(fit["gap"], [3 * x for x in clock])
    c = cos_range(phase)
    return bounds(fit["origin"], product(fit["contrast"], [1 - c[1], 1 - c[0]]), -1)


def run(manifest):
    raw = manifest.read_bytes()
    assert sha256(raw).hexdigest() == collar.LEVEL1_MANIFEST_SHA256
    archive = collar.RER / collar.LEVEL1
    assert sha256(archive.read_bytes()).hexdigest() == collar.LEVEL1_SHA256
    assert (
        json.loads(raw)["files"]["level1/" + archive.name]["sha256"]
        == collar.LEVEL1_SHA256
    )
    with np.load(archive, allow_pickle=False) as data:
        mouths, peers, backs, rows, el = (
            data[k]
            for k in ("mouths", "neighbors", "reverse", "primary_rows", "electric")
        )
    vals = collar.band_values()
    rotations = sorted(
        p
        for p in collar.automorphisms(collar.CELL_SEAMS)
        if np.linalg.det(vals[list(p)].T @ vals) > 0
    )
    assert len(rotations) == 60
    regular = (0, 2, 8)
    left = (0, 1, 2)
    right = (0, 2, 3)
    charts = {r: tuple(sorted(map(int, mouths[r]))) for r in (5, 7, 4)}
    assert charts == {5: left, 7: right, 4: regular}
    for r in charts:
        for slot, a in enumerate(peers[r]):
            j = backs[r, slot]
            assert (
                peers[a, j] == r
                and rows[a, 7] & (1 << int(j))
                and rows[r, 7] & (1 << slot)
            )
    maps = [p for p in rotations if set(p[i] for i in left) == set(right)]
    assert len(maps) == 1 and not any(
        set(p[i] for i in left) == set(regular) for p in rotations
    )
    relabel = maps[0]
    # The native level-1 birth herald at 10 confirms a neutral upper at 11.
    born = repair_terms(6, 0)
    assert rows[10, 0] == 2 and rows[11, 0] == 0 and el[10, 6] == -3 and el[11, 6] == 0
    assert 2 * sum(t.amplitude**2 for t in born if (t.left, t.right) == (5, 4)) == 1
    assert CHARGE_THIRDS[4] == 0 and swap_term(4, 0).flux == 0

    # A confirmed neutral is booked through a vacant path to the source.
    def enrolled_path(start, end):
        from collections import deque

        queue = deque([(start, [start])])
        seen = {start}
        while queue:
            v, path = queue.popleft()
            if v == end:
                return path
            for s, a in enumerate(peers[v]):
                a = int(a)
                reverse = int(backs[v, s])
                if (
                    a not in {10, 11}
                    and a not in seen
                    and rows[v, 7] & (1 << s)
                    and rows[a, 7] & (1 << reverse)
                ):
                    seen.add(a)
                    queue.append((a, path + [a]))
        raise ValueError("No custody route")

    route_file = collar.RER / "model/experiments/joined_seam/current_epoch_records.json"
    raw_route = route_file.read_bytes()
    assert (
        sha256(raw_route).hexdigest()
        == "a3b29a1876389c974518ced2a800e6df1c1ae97ce2f4396dae3bebfb4d110581"
    )
    dwells = json.loads(raw_route)["gateway_clock_custody"]["isolated_seam_dwell_order"]
    assert len(dwells) == 84
    matrices = {}

    def route(a, b):
        if (a, b) in matrices:
            return matrices[a, b]
        s = int(np.flatnonzero(peers[a] == b)[0])
        j = int(backs[a, s])
        x, y = int(mouths[a, s]), int(mouths[b, j])
        p = next(z for z in rotations if z[0] == x)
        q = next(z for z in rotations if z[0] == y)
        names = list(p) + [12 + y for y in q]
        word = np.eye(24)
        for u, v in dwells:
            i, j = names[u], names[v]
            if i < 12 <= j or j < 12 <= i:
                assert {i, j} == {x, 12 + y}
            else:
                assert collar.cell_adjacency()[i % 12, j % 12]
            word[[i, j]] = word[[j, i]]
        M = word[12:, :12]
        assert np.array_equal(M.T @ M, np.eye(12))
        matrices[a, b] = M
        return M

    u = np.ones(12) / sqrt(12)
    native = (u + vals @ np.ones(3) / sqrt(3)) / sqrt(2)
    mapped = np.empty(12)
    mapped[list(relabel)] = native
    clocks = {}
    for owner in charts:
        hits, p = read(f"clock/{owner}", np.sin(T / 2) ** 2)
        clocks[owner] = dict(hits=hits, range=[2 * asin(sqrt(q)) for q in p])
    # The passband bound and the separate first-branch clock resolve the cosine alias.
    assert all(2 * entry["range"][1] < pi for entry in clocks.values())
    records = {}
    for label, owner, sender, shape in [
        ("left", 5, 7, native),
        ("mapped", 7, 5, mapped),
        ("fixed_axes", 7, 5, native),
        ("regular", 4, 7, native),
    ]:
        M = route(sender, owner)
        # The arms are precompensated using the measured port correspondence.
        sent = M.T @ shape
        p = np.r_[M @ sent, [0.0, 0.0, 0.0]]
        h, zero, P, levels = spectrum(charts[owner], vals)
        experiments = []
        for n, (e, Q) in enumerate(levels):
            if label == "fixed_axes" and n != 1:
                continue
            phase0 = P @ p
            phase1 = Q @ p
            a, b = np.linalg.norm(phase0) ** 2, np.linalg.norm(phase1) ** 2
            accepted = a + b
            incoming = (phase0 + phase1) / sqrt(accepted)
            launch_hits, _ = read(f"launch/{label}/{n}", accepted)
            means = []
            counts = []
            for k in range(4):
                # Direct full open-collar dynamics; the receiver is the simple incoming address pointer.
                state = expm(-1j * k * T * h) @ incoming
                prob = abs(p @ state) ** 2
                assert (
                    abs(
                        prob
                        - (a * a + b * b + 2 * a * b * cos((e - zero) * k * T))
                        / accepted
                    )
                    < 1e-12
                )
                got, _ = read(f"pass/{label}/{n}/{k}", accepted)
                hits, interval = read(f"return/{label}/{n}/{k}", prob, got)
                counts.append([got, hits])
                means.append(interval)
            data = dict(
                line=n,
                group_dimension=int(np.rint(np.trace(Q))),
                admission_probability=float(accepted),
                initial_passes=launch_hits,
                counts_pass_return=counts,
                intervals=means,
                nominal_gap=e - zero,
                contrast_peak_to_trough=4 * a * b / accepted,
            )
            if label != "fixed_axes":
                local = fit(means, clocks[owner]["range"])
                predict = forecast(local, clocks[owner]["range"])
                assert agrees(predict, means[3])
                data.update(inferred=local, held_forecast=predict)
            experiments.append(data)
        records[label] = dict(
            owner=owner,
            sender=sender,
            loading=enrolled_path(11, sender),
            mouths=charts[owner],
            receiver_port_correspondence=np.argmax(M, axis=0).tolist(),
            lines=experiments,
        )
    cross = []
    for a, b in zip(records["left"]["lines"], records["mapped"]["lines"], strict=True):
        pred = forecast(a["inferred"], clocks[7]["range"])
        assert agrees(pred, b["intervals"][3])
        cross.append(pred)
    # Reorienting only the transported probe distinguishes the middle component.
    a = records["mapped"]["lines"][1]["intervals"][2]
    b = records["fixed_axes"]["lines"][0]["intervals"][2]
    assert not agrees(a, b)
    mid = records["left"]["lines"][1]["inferred"]["gap"]
    assert all(
        not agrees(mid, line["inferred"]["gap"]) for line in records["regular"]["lines"]
    )
    # Factor-isolated electric control. A one-stock excursion through each mouth
    # fixes the complete change of the three outer link words on this tree.
    central = 5
    references = []
    for port in charts[central]:
        slot = int(np.flatnonzero(mouths[central] == port)[0])
        leaf = int(peers[central, slot])
        choices = [
            int(w)
            for s, w in enumerate(peers[leaf])
            if w not in {*peers[central], central, 10, 11, *[r[-1] for r in references]}
            and rows[leaf, 7] & (1 << s)
            and rows[w, 7] & (1 << int(backs[leaf, s]))
        ]
        if not choices:
            raise ValueError("No enrolled outside colour reference")
        references.append((central, leaf, min(choices)))
    # The three outward fluxes of -1 third each continue through the leaf to
    # one compensating colour stock. Internal port motion stays with one owner.
    lower = swap_term(5, 0, -1)
    upper = swap_term(4, 0, -1)
    assert (lower.flux, upper.flux) == (2, -1)
    assert swap_term(lower.left, lower.right, lower.flux).flux == -1
    h, z, P, lines = spectrum(charts[5], vals)
    onsite = (lower.flux**2 - 1) / 36
    lower_h = h + np.diag([0.0] * 12 + [onsite] * 3)
    p = np.r_[native, [0.0, 0.0, 0.0]]
    Q = lines[1][1]
    inc = (P + Q) @ p
    admission = float(np.vdot(inc, inc).real)
    inc /= sqrt(admission)
    charged = []
    largest = 0
    for k in range(4):
        neutral = abs(p @ expm(-1j * k * T * h) @ inc) ** 2
        signal = abs(p @ expm(-1j * k * T * lower_h) @ inc) ** 2
        largest = max(largest, abs(signal - neutral))
        got, _ = read(f"charged/pass/{k}", admission)
        hits, ci = read(f"charged/return/{k}", signal, got)
        assert agrees(ci, records["left"]["lines"][1]["intervals"][k])
        charged.append(
            dict(accepted=got, returns=hits, interval=ci, nominal=float(signal))
        )
    charged_control = dict(
        reference_paths=references,
        charged_loading=enrolled_path(10, 7),
        outward_baseline_thirds=-1,
        c4_field_action_per_exchange_action=1,
        additional_energy_at_each_held_site=float(onsite),
        receiver_5_middle_line_same_input_filter=charged,
        maximum_absolute_probability_change=float(largest),
    )
    return dict(
        release=collar.RELEASE,
        charged_control=charged_control,
        manifest_sha256=collar.LEVEL1_MANIFEST_SHA256,
        archive_sha256=collar.LEVEL1_SHA256,
        source_partner=[10, 11],
        source_charge_thirds=0,
        trials_per_appointment=SHOTS,
        proper_map_5_to_7=list(relabel),
        clocks=clocks,
        records=records,
        cross_owner_held_forecasts=cross,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, default=MOUNT)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.manifest)
    if args.verify:
        compare(
            json.loads(json.dumps(result)),
            json.loads((HERE / "readings.json").read_text()),
        )
        print(
            "Verified three enrolled receiver clocks, chart transport, geometry control and held readings."
        )
    else:
        print(json.dumps(result, indent=2))
