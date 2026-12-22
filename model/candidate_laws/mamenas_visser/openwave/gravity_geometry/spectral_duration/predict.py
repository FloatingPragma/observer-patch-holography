"""Predict the two same-path clock readings using the law and the formation archive."""

import argparse
from functools import lru_cache
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import USB, archive_json, digest  # noqa: E402
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402
from model.experiments.mamenas_visser_formation.reader import peer  # noqa: E402

ACTIVE = math.sqrt(2)
SEAMS = tuple(tuple(e) for e in law.LABELLING)
INCIDENT = [[e for e in SEAMS if p in e] for p in range(12)]
GENERATORS = law.generators(*law.port_vectors())
PHASES = (0, np.pi / 2)


def record(filename, value, write):
    dest = HERE / filename
    rounded = json.loads(
        json.dumps(value, allow_nan=False),
        parse_float=lambda x: float(f"{float(x):.11g}"),
    )
    if write:
        dest.write_text(json.dumps(rounded, indent=2, allow_nan=False) + "\n")
    elif json.loads(dest.read_text()) != rounded:
        raise ValueError(
            f"{filename} differs from the independently recomputed results"
        )
    return rounded


@lru_cache(maxsize=None)
def turn(p, q, sector):
    u = law.seam_unitary(law.seam_terms(GENERATORS[p], GENERATORS[q]), ACTIVE)
    rot = u[3 * sector : 3 * sector + 3, 3 * sector : 3 * sector + 3]
    assert np.max(abs(rot.imag)) < 1e-14
    return rot.real


def projector(v):
    return np.outer(v, v.conj())


@lru_cache(maxsize=24)
def hand(port, sector):
    edges = INCIDENT[port]
    rotations = [turn(*e, sector) for e in edges]
    rotation = rotations[0]
    rv = Rotation.from_matrix(rotation).as_rotvec()
    gamma = float(np.linalg.norm(rv))
    axis = rv / gamma
    x = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    x /= np.linalg.norm(x)
    rotating = (x - 1j * np.cross(axis, x)) / np.sqrt(2)
    np.testing.assert_allclose(
        rotation @ rotating, np.exp(1j * gamma) * rotating, atol=1e-13
    )
    np.testing.assert_allclose(rotation @ axis, axis, atol=1e-13)
    np.testing.assert_allclose(
        [np.trace(r) for r in rotations], 1 + 2 * np.cos(gamma), atol=2e-14
    )
    mean = np.mean(rotations, axis=0)
    eig, vec = np.linalg.eig(mean)
    eligible = np.flatnonzero(
        (abs(eig.imag) < 1e-11) & (eig.real < 1 - 1e-12) & (eig.real > 0)
    )
    j = eligible[np.argmax(eig.real[eligible])]
    lam = float(eig[j].real)
    v = vec[:, j].real
    v *= np.sign(v[np.argmax(abs(v))])
    np.testing.assert_allclose(mean @ v, lam * v, atol=1e-13)
    assert math.cos(gamma) - 1e-12 <= lam < 1
    spin = 1j * law.hat(v)
    durations = [(spin @ spin + sign * spin) / 2 for sign in (1, -1)]
    xs = [projector((axis + sign * rotating) / np.sqrt(2)) for sign in (1, -1)]
    analyzers = [
        projector((axis + np.exp(1j * phi) * rotating) / np.sqrt(2)) for phi in PHASES
    ]
    return dict(
        gamma=gamma,
        lam=lam,
        axis=axis,
        rotating=rotating,
        v=v,
        rotations=rotations,
        line=xs,
        duration=durations,
        analyzers=analyzers,
    )


@lru_cache(maxsize=None)
def gains(p, q, forward, sector, two):
    h = hand(p, sector)
    gateway = (p, q) if forward else (q, p)
    steps = [gateway] + ([INCIDENT[q][0]] if two else [])
    factors = []
    for probe in h["analyzers"]:
        gs = []
        for e in steps:
            r = turn(*e, sector)
            gs.append(
                float(np.clip(1 - np.trace((r @ probe @ r.T) @ probe).real, 0, 1))
            )
        factors.append(gs)
    return np.array(factors)


def stop_modes(gamma, lam, p):
    # Independent fair source and reference appointments. The source ticks with
    # probability one half; the reference clock uses its measured p.
    rho = 0.5 / np.asarray(p)
    line = 1 / (1 + rho * (1 - np.exp(1j * gamma)))
    k = np.log1p(rho * (1 - lam))
    return np.angle(line), k, abs(line)


def compare(gamma, lam, pa, pb):
    wa, ka, va = stop_modes(gamma, lam, pa)
    wb, kb, vb = stop_modes(gamma, lam, pb)
    return wa / wb - 1, (ka / kb) * (wb / wa), wa, wb, va, vb


def active_stocks(raw):
    u = raw.astype(np.uint32)
    word = u[:, 0] + (u[:, 1] << 8)
    marks = u[:, 2] + (u[:, 3] << 8) + (u[:, 4] << 16) + (u[:, 5] << 24)
    sectors = (word[:, None] >> np.arange(12)) & 1
    stocks = np.zeros((len(u), 12, 3))
    stocks[:, :, 0] = 1
    for j, e in enumerate(SEAMS):
        active = (marks >> j) & 1
        for p in e:
            for s in (0, 1):
                sel = (sectors[:, p] == s) & (active != 0)
                stocks[sel, p] = stocks[sel, p] @ turn(*e, s).T
    return sectors, stocks


def board_material(level, cfg, manifest):
    n = 20 * 4**level
    hashes = {}

    def read(suffix, size):
        f = USB / f"L{level}.{suffix}"
        assert digest(f) == manifest[f.name]["sha256"]
        hashes[f.name] = manifest[f.name]["sha256"]
        return np.frombuffer(f.read_bytes(), dtype="u1").reshape(n, size)

    gates = read("gates", 3)
    raw = read("internal", 9)
    sectors, stocks = active_stocks(raw)
    neighbors = np.array([peer(cfg, level, i, j) for i in range(n) for j in range(3)])
    return gates, sectors, stocks, neighbors, hashes


def clock_stream(gates, sectors, stocks, exclude=None):
    n = len(gates)
    refs = np.full(n, -1, int)
    for i, e in enumerate(SEAMS):
        disjoint = ~np.any(np.isin(gates & 15, e), axis=1)
        if exclude is not None:
            disjoint &= ~np.any(np.isin(np.array(SEAMS)[exclude], e), axis=1)
        refs[(refs < 0) & disjoint] = i
    assert min(refs) >= 0
    e1, e2 = np.array(SEAMS)[refs].T
    ids = np.arange(n)
    cross = sectors[ids, e1] != sectors[ids, e2]
    dots = np.sum(stocks[ids, e1] * stocks[ids, e2], axis=1)
    rates = np.where(cross, 0.5, np.clip((1 - dots * dots) / 2, 0, 0.5))
    # Remove roundoff on exactly equal pure stocks. The smallest remaining
    # positive rate is recorded and is separated from the numerical zero region.
    rates[rates < 1e-14] = 0
    return refs, rates


def population(level, cfg, manifest):
    gates, sectors, stocks, neighbors, hashes = board_material(level, cfg, manifest)
    n = len(gates)
    ids = np.arange(n)
    refs, rates = clock_stream(gates, sectors, stocks)
    src = np.repeat(ids, 3)
    dest = neighbors[:, 0]
    slot = np.tile(np.arange(3), n)
    gate = gates.ravel()
    p = (gate & 15).astype(int)
    q = (gate >> 4).astype(int)
    assert np.all(gates[dest, neighbors[:, 1]] == (q + 16 * p))
    pa = rates[src]
    pb = rates[dest]
    valid = (pa > 0) & (pb > 0)
    stats = []
    selected = {}
    for sct in (0, 1):
        ss = np.full(3 * n, np.nan)
        qq = ss.copy()
        vis = np.zeros(3 * n, bool)
        vis2 = vis.copy()
        coeff = np.zeros((3 * n, 2))
        for p0 in np.unique(p):
            h = hand(int(p0), sct)
            pick = valid & (p == p0)
            ss[pick], qq[pick], *_ = compare(h["gamma"], h["lam"], pa[pick], pb[pick])
            for q0 in np.unique(q[p == p0]):
                for forward in (False, True):
                    m = (p == p0) & (q == q0) & ((src < dest) == forward)
                    if not m.any():
                        continue
                    for two, target in [(False, vis), (True, vis2)]:
                        g = gains(int(p0), int(q0), forward, sct, two)
                        c = (g / 2).prod(axis=1)
                        target[m] = min(c) >= 0.01
                        if not two:
                            coeff[m] = c
        resolved = valid & vis
        pos = resolved & (ss > 1e-10)
        neg = resolved & (ss < -1e-10)
        window = resolved & (ss >= 0.95) & (ss <= 1.05)
        assert np.all(qq[pos] > 1 - 2e-12) and np.all(qq[neg] < 1 + 2e-12)

        def span(a):
            return (
                [float(a.min()), float(np.median(a)), float(a.max())]
                if len(a)
                else None
            )

        counts = dict(
            total=3 * n,
            silent_clock=int((~valid).sum()),
            both_clocks_run=int(valid.sum()),
            one_step_above_gain_floor=int(vis.sum()),
            both_clocks_and_gain=int(resolved.sum()),
            two_step_clocks_and_gain=int((valid & vis2).sum()),
            red=int(pos.sum()),
            blue=int(neg.sum()),
            zero_shift=int(resolved.sum() - pos.sum() - neg.sum()),
            near_one=int(window.sum()),
        )
        stats.append(
            dict(
                sector=sct,
                counts=counts,
                near_one_Q_min_median_max=span(qq[window]),
                positive_s_min_median_max=span(ss[pos]),
                positive_Q_min_median_max=span(qq[pos]),
            )
        )
        if level in (0, 2):
            # A canonical acquisition in each class, never maximize agreement with the sky.
            for name, mask in [
                ("visible", resolved),
                ("red", pos),
                ("near_one", window),
                ("two_step", valid & vis2),
                ("matched_clock", vis),
                ("no_terminal_transfer", valid & (np.max(coeff, axis=1) < 1e-14)),
            ]:
                ix = np.flatnonzero(mask)
                if not len(ix):
                    continue
                j = int(ix[0])
                a = int(src[j])
                b = int(dest[j])
                g, h0 = int(p[j]), int(q[j])
                selected[f"{sct}_{name}"] = dict(
                    level=level,
                    cell=a,
                    peer=b,
                    slot=int(slot[j]),
                    source_port=g,
                    receiver_port=h0,
                    forward=a < b,
                    sector=sct,
                    source_clock_edge=list(SEAMS[refs[a]]),
                    receiver_clock_edge=list(SEAMS[refs[b]]),
                    p_source=float(pa[j]),
                    p_receiver=float(pb[j]),
                    two_step=name == "two_step",
                    matched=name == "matched_clock",
                )
    return dict(
        level=level,
        files=hashes,
        ncells=n,
        stationary_clocks=int((rates > 0).sum()),
        minimum_positive_clock=float(rates[rates > 0].min()),
        results=stats,
        selected_experiments=selected,
    )


def build():
    cfg = archive_json("protocol.json")
    assert cfg["candidate_sha256"] == digest(Path(law.__file__))
    files = json.loads((USB / "manifest.json").read_text())["files"]
    sources = []
    for port in range(12):
        for sector in (0, 1):
            h = hand(port, sector)
            g, retention = h["gamma"], h["lam"]
            sources.append(
                dict(
                    port=port,
                    sector=sector,
                    seam=INCIDENT[port][0],
                    gap_rad=g,
                    decay_per_active_tick=retention,
                    duration_active_ticks=-1 / math.log(retention),
                    duration_axis=h["v"].tolist(),
                    duration_marker_contrast=[
                        float(np.trace(pr @ (h["duration"][0] - h["duration"][1])).real)
                        for pr in h["analyzers"]
                    ],
                )
            )
    return dict(
        design_sha256=digest(HERE / "DESIGN.md"),
        law_sha256=cfg["candidate_sha256"],
        protocol_sha256=digest(USB / "protocol.json"),
        manifest_sha256=digest(USB / "manifest.json"),
        source_standards=sources,
        populations=[population(level, cfg, files) for level in (0, 1, 2, 6)],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    record("native-predictions.json", build(), args.write)
    print(
        "Verified source spectra, independent transient, and all native gateway forecasts on four screens."
    )
