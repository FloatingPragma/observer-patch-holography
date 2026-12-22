"""Read the memory only from the named receivers' delivered messages."""

from pathlib import Path
import numpy as np
import sys, json
from .wave import FINE, OFFSET, LAW, settings
from .replay import delivered
from model.candidate_laws.unison_tally.meters import OPEN, OTHER, FROM_ZERO, require
from model.candidate_laws.unison import versions

ERR = 0.5001 / FINE


def collect(lab):
    rows, n, width = lab.shape
    require(width == 8 + n, "packets")
    if rows < 4:
        return

    def once(k):
        a = lab[:, :, k]
        require(np.all((a > 0).sum(axis=0) == 1), "stagger")
        return a.max(axis=0).astype(np.int64)

    gain = once(OTHER) - once(OPEN)
    require(min(gain) > 0, "gain")
    echo = lab[:, :, 4 : 4 + n]
    if not np.all((echo > 0).sum(axis=0) == 1):
        return
    delta = echo.max(axis=0) - once(OPEN)[:, None]
    r, rem = np.divmod(delta, 2 * gain[:, None])
    require(not rem.any() and (r == r.T).all() and not np.diag(r).any(), "echo")
    adjacent = (r == 1).astype(float)
    require((adjacent.sum(1) == 3).all(), "degree")
    origin = once(FROM_ZERO) - gain * r[0]
    require(np.array_equal(origin, once(OPEN)), "clock transfer")
    out = []
    for h in range(n):
        packets = lab[:, h, -4:]
        require((packets[:, 0] == 0).sum() == 1, "missing mark")
        require(not packets[packets[:, 0] == 0].any(), "undated")
        ordered = packets[packets[:, 0].argsort()[1:]]
        tick, rem = np.divmod(ordered[:, 0] - origin[h], gain[h])
        require(
            not rem.any() and np.array_equal(tick, np.arange(len(tick))),
            "clock support",
        )
        out.append(ordered[:, 1:])
    return adjacent, np.stack(out, axis=1) / FINE


def cosfit(x, err):
    # Given each projected frame with error at most err, constrain cos(omega)
    # linearly against ALL consecutive triples. Keep ties and silent channels.
    a = x[1:-1]
    b = (x[:-2] + x[2:]) / 2
    require(np.all((abs(a) > err) | (abs(b) <= 3 * err)), "silent channel")
    c = np.divide(b, a, out=np.zeros_like(b), where=abs(a) > err)
    diff = np.divide(2 * err, abs(a), out=np.full_like(b, 2), where=abs(a) > err)
    low = np.maximum(-1, (c - diff).max(axis=0))
    high = np.minimum(1, (c + diff).min(axis=0))
    require((low <= high).all(), "no frequency fits")
    return np.arccos(np.stack([high, low], axis=-1))


def ordered(a, b):
    return float(a[0]) <= float(b) <= float(a[1])


def review(name, lab):
    data = collect(lab)
    if data is None:
        return dict(rows=len(lab), coverage=False)
    A, x = data
    rows, n, _ = x.shape
    angle = (versions.THETA if name == "spindle" else 0) + OFFSET
    expected = np.cos(angle)
    # Check separate time changes and destruction of all storage order.
    y = lab[::-1].copy()
    h = np.arange(n)
    y[:, :, : 4 + n] = np.where(
        y[:, :, : 4 + n], y[:, :, : 4 + n] * (2 + h % 3)[:, None] + h[:, None], 0
    )
    y[:, :, -4] = np.where(y[:, :, -4], y[:, :, -4] * (2 + h % 3) + h, 0)
    check = collect(y)
    require(all(np.array_equal(a, b) for a, b in zip(data, check)), "clock convention")
    # Local projection first, no preparation, eigenvalues, pulse setting or clock rate.
    v = x[:, :, 0]
    a = v[1:-1]
    contact = a @ A
    b = (v[2:] + v[:-2]) * 1.25 - contact / 2
    # b = cos(theta) * a with uncertainty 4*ERR on b and ERR on a.
    hits = np.argwhere(abs(a.T) > 0.001)
    require(len(hits) > 0, "no resolved local triple")
    i, t = hits[0]
    lo, hi = sorted([(b[t, i] - 5 * ERR) / a[t, i], (b[t, i] + 5 * ERR) / a[t, i]])
    require(lo <= expected[0] <= hi, "local inversion")
    local = np.arccos(np.clip((3 + 2 * np.array([hi, lo])) / 5, -1, 1))
    sel = slice(t + 1, None)
    estimate = b[sel] - ((lo + hi) / 2) * a[sel]
    require(
        (abs(estimate) <= 5 * ERR + (hi - lo) * abs(a[sel]) / 2).all(), "later response"
    )
    wrong = int((abs(b[sel] - a[sel]) > 5 * ERR).sum())
    erased = int(
        (
            abs(v[2:][sel] - (contact[sel] + 2 * expected[0] * a[sel]) / 5) > 2 * ERR
        ).sum()
    )
    # Rest estimate from the earliest resolved middle reading only.
    rest = v.mean(axis=1)
    ids = np.flatnonzero(abs(rest[1:-1]) > 0.0001)
    first = []
    if len(ids):
        j = ids[0]
        first = cosfit(rest[j : j + 3], ERR).tolist()
    # Withhold every later time. Use only two measured frames in the forecast.
    val, U = np.linalg.eigh(A)
    require(np.max(abs(A @ U - U * val)) < 1e-10, "spectral check")
    z = U.T @ x
    diag = (val[:, None] + 2 * expected) / 5
    require(np.all(abs(diag) <= 1 + 1e-12), "unitarity")
    omega = np.arccos(np.clip(diag, -1, 1))
    err = ERR * np.sqrt(n) + 1e-9
    axes = cosfit(z, err)
    # The constant eigenpair has eigenvalue exactly three.
    omega[-1] = np.arccos((3 + 2 * expected) / 5)
    require(
        ((axes[:, :, 0] <= omega) & (omega <= axes[:, :, 1])).all(), "spectral shift"
    )
    p, q = z[0], z[1]
    worst = 0.0
    for k in range(2, rows):
        p, q = q, 2 * diag * q - p
        worst = max(worst, float(np.max(abs(q - z[k])) / (2 * k * err)))
    require(worst <= 1, "forecast")
    # Include every nonconstant eigenspace. At repeated eigenvalues,
    # intersect all component bounds rather than count polarization.
    groups = np.split(np.arange(n - 1), np.flatnonzero(np.diff(val[:-1]) > 1e-9) + 1)
    mean = cosfit(x.mean(axis=1), ERR)
    ref = mean[1] - mean[2, ::-1]
    shifts = []
    for g in groups:
        iv = np.stack([axes[g, :, 0].max(axis=0), axes[g, :, 1].min(axis=0)], axis=-1)
        require((iv[:, 0] <= iv[:, 1]).all(), "inconsistent modes")
        if ref[0] <= 0 or iv[0, 0] <= 0:
            continue
        beat = iv[1] - iv[2, ::-1]
        if beat[0] <= 0:
            continue
        ratio = beat / ref[::-1]
        # For finite splittings the continuum prediction uses the two sums.
        # If both sidebands have identical additive spatial term, subtract
        # their two dispersion equations. No derivative approximation.
        cont = (mean[1] + mean[2]) / (iv[1] + iv[2])[::-1]
        # Under a discrete difference shift, cos(w-)-cos(w+) is COMMON
        # across modes. Inverting with the measured sum gives a finite bound.
        lower, upper = (iv[1] + iv[2]) / 2
        span = np.sin([lower, upper])
        denom = np.array([1.0 if lower <= np.pi / 2 <= upper else max(span), min(span)])
        phase_ref = np.sin((mean[1] + mean[2]) / 2)
        require(0 < min(denom) and (mean[1, 1] + mean[2, 1]) / 2 < np.pi / 2, "branch")
        predicted = 2 * np.arcsin(phase_ref * np.sin(ref / 2) / denom)
        lattice = predicted / ref[::-1]
        point = omega[g[0]]
        expect = (point[1] - point[2]) / (omega[-1, 1] - omega[-1, 2])
        require(ordered(ratio, expect), "splitting")
        shifts.append(
            dict(
                eigen=float(val[g[0]]),
                phase=iv.tolist(),
                ratio=ratio.tolist(),
                continuum=cont.tolist(),
                lattice=lattice.tolist(),
                fail_cont=bool(ratio[0] > cont[1] or ratio[1] < cont[0]),
                fail_lattice=bool(ratio[0] > lattice[1] or ratio[1] < lattice[0]),
            )
        )
    return dict(
        rows=len(lab),
        coverage=True,
        home=int(i),
        calibration=int(t + 1),
        triples=int(a[sel].size),
        local=local.tolist(),
        common=first,
        rest=mean.tolist(),
        wrong=wrong,
        erased=erased,
        modes=len(groups),
        spectral=(rows - 2) * (n - 1) * 3,
        worst=worst,
        split=len(shifts),
        fail_cont=sum(k["fail_cont"] for k in shifts),
        fail_lattice=sum(k["fail_lattice"] for k in shifts),
        measured=shifts,
    )


def local_star(lab):
    # Secondary local-only test. No range to distant homes or epoch
    # shared by the whole sphere is assumed.
    if len(lab) < 4:
        return None
    h = 0
    open_ = lab[:, :, OPEN].max(axis=0).astype(np.int64)
    gains = lab[:, :, OTHER].max(axis=0) - open_
    require(min(gains) > 0, "gain")
    echo = lab[:, 0, 4 : 4 + len(gains)].max(axis=0)
    near = np.flatnonzero(echo - open_[h] == 2 * gains[h])
    require(len(near) == 3, "adjacent")

    def local(q):
        offset = lab[:, q, FROM_ZERO].max() - (q != h) * gains[q]
        require(offset == open_[q], "unmatched start")
        records = lab[:, q, -4:]
        keep = records[records[:, 0] > 0]
        t, rest = np.divmod(keep[:, 0] - offset, gains[q])
        require(not rest.any() and set(t) == set(range(len(t))), "grid")
        return keep[np.argsort(t), 1] / FINE

    x = local(h)
    y = sum(local(k) for k in near)
    middle = x[1:-1]
    measured = 1.25 * (x[2:] + x[:-2]) - y[1:-1] / 2
    ix = np.flatnonzero(abs(middle) > 0.001)
    if not len(ix):
        return None
    j = ix[0]
    lo, hi = sorted((measured[j] + np.array([-5.0, 5.0]) * ERR) / middle[j])
    require(
        np.all(
            abs(measured - (lo + hi) / 2 * middle)
            <= 5 * ERR + abs(middle) * (hi - lo) / 2
        ),
        "local test",
    )
    return dict(
        local=np.arccos(np.clip((3 + 2 * np.array([hi, lo])) / 5, -1, 1)).tolist(),
        tested=int(len(middle) - 1 - j),
        opening=int(j + 1),
    )


def read(info, tape, name, arm):
    result = review(name, tape["lab"])
    result["secondary"] = local_star(tape["lab"])
    return result, None


def run(root, panel):
    scores = {}
    for name, key, _, a, _ in delivered(root, LAW, settings(panel), read):
        scores[name + "_" + key] = a
        print(
            name,
            key,
            {k: v for k, v in a.items() if k not in ("measured", "rest")},
            flush=True,
        )
    (root / "result.json").write_text(
        json.dumps(scores, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    run(Path(sys.argv[2]), sys.argv[1])
