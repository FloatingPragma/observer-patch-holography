"""Six Spindle observers. Predictors receive settings and transfers only."""

import json
from itertools import permutations

import numpy as np
from scipy.special import ndtr, ndtri

from ..chime import ports, sphere
from ..unison_loom import balance, carrier, connection as cn, reader
from . import clock_trial, growing_view, relay_echo, round_trip, spread, trial_booking
from .clock import HERE

HOMES = (199, 242, 133, 115, 0, 319)
OTHER = tuple((i, j) for i, j in permutations(range(6), 2) if min(i, j) < 4)
TEST = ((4, 5), (5, 4))
PLAN = "b367bb282ea291f8efad9772aa2c540caf07d622ebf36f523dea3a8da0488335"


def histories():
    if trial_booking.digest(HERE / "SIX_PLAN.md") != PLAN:
        raise ValueError("plan changed")
    for group, root in [("fit", HERE), ("check", HERE / "clock_replica")]:
        if trial_booking.digest(root / "manifest.json") != growing_view.PINS[group]:
            raise ValueError("manifest changed")
        for key, row in json.loads((root / "manifest.json").read_bytes()).items():
            if key.startswith("L2-"):
                info, tape, _ = clock_trial.read(root, key, row)
                yield group, key, info, tape


def toggle(z, edges):
    """Swap the halves of the continuous half-normal percentile. Keep signs."""
    other = z.copy()
    u = 2 * ndtr(abs(z[edges])) - 1
    other[edges] = np.sign(z[edges]) * ndtri(0.5 + 0.5 * ((u + 0.5) % 1.0))
    if not np.isfinite(other).all() or (z * other <= 0).any():
        raise ArithmeticError("unresolved opening")
    return other


def trajectory(mesh, port, z, gains):
    a = np.expm1(1j * z)[:, None, None]
    u = np.eye(5) + a * ports.P[port] + a.conj() * ports.Q[port]
    e = np.zeros_like(u)
    series, at = [], {}
    for t, j in enumerate(gains, 1):
        loop, grad = mesh.evaluate(u)
        series.append(cn.channels(loop))
        if t in (26, 32):
            at[t] = u, e, grad
        u, e = mesh.step(u, e, j, grad)
    return np.array(series), at


def reflected(mesh, start, gains, k, change, restore=False):
    """Replace one central contribution in the conditional calculation."""
    u, e, grad = start[k]
    delta = change[:, None, None] * cn.Y
    u, e = mesh.step(u, e, gains[k - 1], grad + delta)
    out = []
    for t, j in enumerate(gains[k : k * 2]):
        loop, grad = mesh.evaluate(u)
        out.append(cn.channels(loop))
        if restore and t == 0:
            grad -= delta
        u, e = mesh.step(u, e, j, grad)
    return np.array(out)


def settings(info, first, fit, *, timing=False):
    """No loop, closing or hand outcomes. The control does not change the law."""
    m, mesh = reader.layout(info), cn.Mesh(info)
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    B = 6 * C / abs(C).sum(axis=0)
    if not np.array_equal(mesh.ends, m.pair):
        raise ValueError("inconsistent ordering")
    codes = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    code = codes[m.pair[:, 0], :64, m.slot[:, 0]].T
    gains = code // 3 % 3 - code // 27
    z = np.sqrt(cn.S) * first / 2
    faces = np.asarray(info["faces"])[list(HOMES)]
    if len(np.unique(faces)) != 18:
        raise ValueError("shared meter")
    unit = spread.unit(carrier.spatial(carrier.oriented(info)[0])[0])
    sky = spread.unit(unit[faces].sum(1))
    angle = np.arccos(np.clip(sky @ sky.T, -1.0, 1.0))
    np.fill_diagonal(angle, 0.0)
    true, at = trajectory(mesh, m.port, z, gains)
    # Independent prefix/suffix products and Taylor propagation for the early part.
    check = round_trip.predict(m, z, gains[:44])[0]
    error = float(abs(check - true[:44]).max())
    if error > 2.0e-5:
        raise ArithmeticError(error)
    altered, bounce, late, kick = {}, {}, {}, {}
    for i, home in enumerate(HOMES):
        edges = np.flatnonzero(D[home])
        v = toggle(z, edges)
        np.testing.assert_allclose(toggle(v, edges), z, atol=1.0e-9, rtol=1.0e-8)
        opp, _ = trajectory(mesh, m.port, v, gains[:44])
        altered[i] = opp
        links = (OTHER if fit else OTHER + TEST) if timing else (OTHER if fit else TEST)
        for a, b in links:
            if a != i:
                continue
            for k in (32,) if timing else (26, 32):
                if len(gains) < 2 * k or (k == 32 and fit and not timing):
                    continue
                corners = faces[b]
                base = relay_echo.source(true[k - 1, corners])
                other = relay_echo.source(opp[k - 1, corners])
                change = B[:, corners] @ ((other - base) / 2)
                if np.max(abs(D @ change)) > 1.0e-12:
                    raise ValueError("noncirculating control")
                index = i, b, k
                kick[index] = np.stack([base, other])
                bounce[index] = reflected(mesh, at, gains, k, change)[:, faces[i]]
                if not fit and not timing:
                    late[index] = reflected(mesh, at, gains, k, change, True)[:, faces[i]]
    return dict(
        angle=angle,
        faces=faces,
        actual=true,
        opposite=altered,
        bounce=bounce,
        late=late,
        kick=kick,
        independent44=error,
    )


def axis(ref, other):
    """Unit per meter and time, no difference magnitude used as an observation."""
    u = spread.unit(ref + other)
    diff = ref - other
    w = diff - spread.dot(u, diff)[..., None] * u
    weak = np.linalg.norm(w, axis=-1) < 1.0e-5
    w[weak] = u[weak][..., [1, 0, 3, 2]] * [-1, 1, -1, 1]
    return spread.unit(w)


def panel(p, y, kind, held):
    """Mean signed reading and exact conditional joint noise for these weights."""
    links = TEST if held else OTHER
    length = 44 if kind == "out" else 26
    start = 0 if kind == "out" else 26
    weights = np.zeros((len(links), length, 6, 3, 4))
    values, means = [], []
    for row, (i, j) in enumerate(links):
        who = j if kind == "out" else i
        select = slice(1, 3) if held else slice(0, 1 if who >= 4 else 3)
        corners = p["faces"][who, select]
        when = slice(start, start + length)
        ref = p["actual"][when, corners]
        alt = (
            p["opposite"][i][:length, corners] if kind == "out" else p["bounce"][i, j, 26][:, select]
        )
        w = axis(ref, alt) / (length * len(corners))
        weights[row, :, who, select] = w
        values.append(float(np.sum(w * y[when, corners])))
        means.append(float(np.sum(w * ref)))
    flat = weights.reshape(len(links), -1)
    cov = 3 * flat @ flat.T
    return dict(y=values, calibration_means=means, covariance=cov.tolist())


def comparison(y, ref, null):
    """Information against the null in units of squared detector SD."""
    d = ref - null
    cross = d[..., [1, 0, 3, 2]] * [-1, 1, -1, 1]
    return dict(
        info=float(np.sum(d * d) / 3),
        dot=float(np.sum(d * (y - null)) / 3),
        transverse=float(np.sum(cross * (y - null)) / 3),
    )


def target(p, y):
    result = {}
    for i, j, k in p["bounce"]:
        inc = p["faces"][j, 1:]
        back = p["faces"][i, 1:]
        send = comparison(y[:k, inc], p["actual"][:k, inc], p["opposite"][i][:k, inc])
        r = p["actual"][k : 2 * k, back]
        obs = y[k : 2 * k, back]
        key = i, j, k
        w = p["bounce"][key][:, 1:]
        delayed = p["late"][key][:, 1:]
        kick = p["kick"][key]
        result[f"{HOMES[i]}-{HOMES[j]}-{k}"] = dict(
            outward=send,
            through_partner=comparison(obs, r, w),
            late=comparison(obs, r, delayed),
            kick=kick.tolist(),
            measured_kick=relay_echo.source(y[k - 1, p["faces"][j]]).tolist(),
            early=comparison(obs[: k // 2], r[: k // 2], w[: k // 2]),
        )
    return result


def collect():
    records = {}
    for part, key, info, tape in histories():
        n = info["passes"]
        row = records[key] = dict(group=part, writes=n)
        print(key, n, flush=True)
        if n < 52:
            row["excluded"] = "fewer than 52 active writes"
            continue
        train = part == "fit"
        p = settings(info, tape["lo"][0] - tape["hi"][0], train)
        y = tape["rate"]
        masked = y.copy()
        masked[:, p["faces"][4:, 1:].ravel()] = np.nan
        row.update(
            angles=p["angle"].tolist(), corners=p["faces"].tolist(), independent44=p["independent44"]
        )
        for kind in ("out", "return") if train else ("out",):
            result = panel(p, masked, kind, False)
            if not np.isfinite(result["y"]).all() or result != panel(p, y, kind, False):
                raise ValueError("leakage")
            row[kind] = result
        if not train:
            row["held"] = {kind: panel(p, y, kind, True) for kind in ("out", "return")}
            row["path"] = target(p, y)
    return dict(
        manifests=growing_view.PINS,
        plan=PLAN,
        homes=HOMES,
        other=OTHER,
        targets=TEST,
        records=records,
    )


if __name__ == "__main__":
    (HERE / "six_stations.json").write_text(json.dumps(collect(), allow_nan=False, indent=2) + "\n")
