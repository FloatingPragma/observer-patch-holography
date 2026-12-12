"""Area-weighted work windows, whole-source phase work and optical estimates."""

import argparse
from pathlib import Path
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass import (
    optics as opt,
)
from . import regional as d

m = opt.m
flight = opt.f
C, H, K = flight.C, flight.H, flight.K
HERE = Path(__file__).parent
SLOTS = json.loads(opt.OUT.read_text())["slots"]


def full(period=flight.PERIOD, crop=opt.c.CROP, nodes=m.NP, angles=m.NA):
    """Phase generator prices the completed torus, including the crop seam."""
    assert 2 * crop + 3 < period and angles % 6 == 0
    lam, w, _, k = m.modes(nodes, angles)
    f = 2 * np.pi * np.fft.fftfreq(period)
    x, y = f[:, None], np.fft.rfftfreq(period)[None, :] * 2 * np.pi
    L = 4 * (np.sin(x / 2) ** 2 + np.sin(y / 2) ** 2 + np.sin((x - y) / 2) ** 2)
    mult = np.full(y.shape, 2)
    mult[0, 0] = mult[0, -1] = 1
    clock = 1 / np.sinc(2 * np.arcsin(np.sqrt(L) / 6) / np.pi)
    x, y = np.tril_indices(crop + 1)
    u, v = x - y, y
    entries = []
    for _ in range(6):
        entries.append((u, v))
        u, v = -v, u + v
    outside = np.ones((period, period))
    for pair in entries:
        outside[pair] = 0
    assert outside.sum() == period**2 - 1 - 3 * crop * (crop + 1)
    complement = np.fft.rfft2(outside, norm="ortho")
    stream = np.zeros_like(outside)
    line = np.arange(crop + 1)[:, None]
    energy = np.zeros(2)
    for ev, prob, band in zip(lam, w, k, strict=True):
        a, b = band[: angles // 2].T
        q = np.hstack((np.cos(line * a), -np.sin(line * a)))
        p = np.hstack((np.cos(line * b), np.sin(line * b)))
        field = (q @ p.T) * (2 / angles)
        for pair in entries:
            stream[pair] = field[x - y, y]
        value = -stream.sum() / outside.sum()
        z = np.fft.rfft2(stream, norm="ortho")
        B = z + value * complement
        terms = mult * (
            (1 / ev - 1 / 36) * L * abs(z) ** 2 + (1 - L / 36) * abs(B) ** 2
        )
        energy += prob * np.array([terms.sum(), np.sum(terms * clock)])
    return dict(zip(("local", "phase"), energy * H / (2 * K), strict=True))


def stress(phi, xy, ev):
    """Midpoint normal moment per face, before multiplying h and the variance."""
    at = xy[:, None, :] + m.U
    val = phi[tuple(xy.T)]
    left = phi[tuple(at.transpose(2, 0, 1))]
    adj = at[:, :, None, :] + m.U
    right = phi[tuple(adj.transpose(3, 0, 1, 2))]
    a = m.U @ m.BASIS
    e = left - val[:, None]
    f = right - left[:, :, None]
    D = e @ a / 3
    G = f @ a / 3
    normal = e * np.einsum("nji,ji->nj", D[:, None, :] + G, a) / (2 * ev)
    normal += val[:, None] * left / 3 - np.einsum("ni,nji->nj", e, f) / (6 * ev)
    return np.sum(normal, axis=1) / 2


def prices(xy):
    """Each face and its six neighbours. Half of each seam per endpoint."""
    xy = np.asarray(xy)
    lam, w, theta, k = m.modes()
    u = np.arange(-int(abs(xy).max()) - 2, int(abs(xy).max()) + 3)
    centre = len(u) // 2
    result = np.zeros((len(xy), 4))
    var = np.zeros(len(xy))
    neighbours = xy[:, None, :] + m.U
    for ev, prob, angle, band in zip(lam, w, theta, k, strict=True):
        a, b = band[: m.NA // 2].T
        q = np.hstack((np.cos(u[:, None] * a), -np.sin(u[:, None] * a)))
        p = np.hstack((np.cos(u[:, None] * b), np.sin(u[:, None] * b)))
        field = (q @ p.T) * (2 / m.NA)
        z = field[tuple((centre + xy).T)]
        r = field[tuple((centre + neighbours).transpose(2, 0, 1))]
        cost = (2 / 3) * z**2 + (1 / 2) * np.sum(
            (1 / ev - 1 / 36) * (r - z[:, None]) ** 2 + (r + z[:, None]) ** 2 / 36,
            axis=1,
        )
        gain = np.array([1, angle / np.sin(angle)])
        result[:, :2] += (prob * H / (2 * K)) * cost[:, None] * gain
        result[:, 2:] += (prob * H / K) * stress(field, centre + xy, ev)[:, None] * gain
        var += prob * z**2
    return result, var


def average(a, b, nodes=24, turns=2, angle=0):
    # Unperturbed isotropic coordinates as the common reference chart.
    t, w = np.polynomial.legendre.leggauss(nodes)
    r = np.r_[a, b, (a + b) / 2 + (b - a) / 2 * t]
    direction = np.array(
        [np.cos(angle) - np.sin(angle) / np.sqrt(3), 2 * np.sin(angle) / np.sqrt(3)]
    )
    phi = m.profiles(r[:, None] * direction)
    v = phi**2 @ m.modes()[1]
    f = opt.contrast(v, turns) / (2 * H)
    return (a**3 * f[0] - b**3 * f[1] + 1.5 * (b - a) * np.dot(w, (r * r * f)[2:])) / (
        b * b - a * a
    )


def site_average(a, b):
    # The horizontal axis goes through actual face centres at integer pitches.
    # Integrate -r³ f'(r) using only straight segments between those readings.
    x = np.arange(np.floor(a), np.ceil(b) + 1)
    var = m.profiles(np.column_stack([x, 0 * x])) ** 2 @ m.modes()[1]
    values = np.array(
        [opt.local_ruler(v, r, 2)["edge"] / r for r, v in zip(x, var, strict=True)]
    )
    spans = np.diff(np.clip(x, a, b) ** 4) / 4
    return -(np.diff(values) @ spans) / (b * b - a * a)


def windows(rows):
    orbits = d.disk.axes(max(r["cut"] for r in rows) + 1)
    xy = np.array([o[0] for o in orbits])
    count = np.array([len(o) for o in orbits])
    e, _ = prices(xy)
    e = e * count[:, None]
    radius2 = np.array([d.disk.radius2(*p) for p in xy])
    volumes = []
    for item in rows:
        r = item["radius"]
        est = r * item["slope"] / 2
        local, phase = (np.maximum(0, r * r - radius2) @ e[:, :2]) * np.pi / (2 * C)
        volumes.append(
            dict(
                cut=item["cut"],
                entropy=est,
                local=local,
                phase=phase,
                ratio=est / phase,
            )
        )
    out = []
    for s, t in zip(rows[:-1], rows[1:], strict=True):
        a, b = s["radius"], t["radius"]
        est = C * (b * t["slope"] - a * s["slope"]) / (np.pi * (b * b - a * a))
        test = C * (b * t["canonical"] - a * s["canonical"]) / (np.pi * (b * b - a * a))
        weight = np.clip((b * b - radius2) / (b * b - a * a), 0, 1)
        local, phase, local_rim, phase_rim = weight @ e
        optical = average(a, b)
        out.append(
            dict(
                cuts=[s["cut"], t["cut"]],
                score=est,
                omit_flux=test,
                work_local=local,
                work_phase=phase,
                ratio=est / phase,
                rim_local=local_rim,
                rim_phase=phase_rim,
                eta_with_rim=SLOTS * (est + phase_rim / 2) / (4 * C * optical),
                phase_inside=float(e[radius2 <= t["cut"] ** 2, 1].sum()),
                optical=optical,
                integer_sites=site_average(a, b),
                other_ray=average(a, b, angle=np.pi / 6),
                one_turn=average(a, b, turns=1),
                eta_one_draw=SLOTS * est / (4 * C * optical),
            )
        )
    return volumes, out


def run():
    rows = json.loads((HERE / "entropy.json").read_text())
    volumes, weights = windows(rows)
    floors = {}
    for key in ("score", "work_phase", "rim_phase"):
        x, y = (v[key] / v["optical"] for v in (weights[2], weights[-1]))
        floors[key] = (y - x) / (x + y)
        x, y = (v[key] / v["integer_sites"] for v in (weights[2], weights[-1]))
        floors[key + "_sites"] = (y - x) / (y + x)
    return dict(
        total=full(), slots=SLOTS, volumes=volumes, windows=weights, minimax=floors
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()
    if parser.parse_args().verify:
        flight.verify(result, json.loads((HERE / "survey.json").read_text()))
        print("Verified whole-source and regional work and the optical responses")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
