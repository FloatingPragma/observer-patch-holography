"""Compare a finite modular move at A to signed timing moments at B.

The acquisition contains no angular directions or metric. The requested
modular intervals use only the independently inferred ratios of cut delays.
"""

import json

import numpy as np
from scipy.linalg import eigh, toeplitz

from .registration import HERE, digest

INPUT = HERE / "cut_clock_signs.json"
PRIOR = HERE / "six_cuts.json"
MANIFEST = HERE.parents[1] / "openwave/slice202/receipts/level202-r13952/manifest.json"
WORDS = HERE.parents[1] / "openwave/row_28/local_gain.json"
L = 320
END = 2 * L
PAD = 128
SIGN_ERROR = 1e-12
WORD_ERROR = 1e-9
SHORT = [(j, j - 1) for j in range(7, 0, -1)]
CENTRAL = [(7, 4), (4, 0), (7, 0)]
PAIRS = SHORT + CENTRAL
TICKS = np.arange(101) / 1024


def read(data, direction):
    taps = 2 * np.array([row[direction] for row in data]) - 1
    x = taps[..., 0] + 1j * taps[..., 1]
    e = x[:, :2, 0].sum(1) / np.sqrt(2)
    d = (x[:, :2, 1].sum(1) - x[:, 2:, 1].sum(1)) / 2
    u, v = 4 * SIGN_ERROR, 4 * np.sqrt(2) * SIGN_ERROR
    return e * d, abs(d) * u + abs(e) * v + u * v


class Clock:
    def __init__(self, lag, n):
        c = toeplitz(lag[:n])
        self.s = c.real
        # On the real span of the ordered readings conjugation is
        # the Tomita involution. Delta=C^{-1} conjugate(C).
        w, self.u = eigh(1j * c.imag, self.s, driver="gvd")
        self.gap = 1 - max(abs(w))
        if self.gap < 1e-6:
            raise ValueError("unresolved modular endpoint")
        self.log = np.log1p(-w) - np.log1p(w)

    def move(self, f, t):
        a = self.u.conj().T @ (self.s @ f)
        b = self.u @ (a * np.exp(1j * np.outer(self.log, t)))
        assert abs(b.imag).max() < 1e-9
        return b.real


def cross(data):
    # A difference k-i is implemented with |k-i| actual nonnegative
    # sweeps on the corresponding path. Reverse launch and reading for k<i.
    ab, ea = read(data, "AB")
    ba, eb = read(data, "BA")
    k = np.arange(-PAD, END + PAD) + 0.5
    d = np.rint(k[:, None] - (np.arange(END) + 0.5)).astype(int)
    lag = np.where(d >= 0, ab[abs(d)].imag, -ba[abs(d)].imag)
    delta = np.where(d >= 0, ea[abs(d)], eb[abs(d)])
    first = np.stack([k, k * k / 2])
    return first @ lag, abs(first) @ delta


def windows(home, ratios):
    inner = Clock(home, L)
    outer = Clock(home, END)
    # A fixed broad window on the earlier of the two time intervals.
    x = (np.arange(L) + 0.5) / L
    start = (np.sqrt(x) * (1 - x) ** 2)[:, None]
    h = np.pad(start, ((0, L), (0, 0)))
    a = 2 - ratios
    b = ratios / a
    t = -np.log(a) / (2 * np.pi)
    u = -np.log(b) / (2 * np.pi)

    def both(turn):
        moved = inner.move(start, t * turn)
        return outer.move(np.pad(moved, ((0, L), (0, 0))), u * turn)

    return {
        "start": h,
        "both": both(1),
        "reverse": both(-1),
        "outer_only": outer.move(h, t + u),
    }, [inner.gap, outer.gap]


def measures(mom, dm, f):
    a, b = mom @ f
    ea, eb = dm @ abs(f)
    if np.any(abs(a) <= ea):
        raise ValueError("no signed first moment")
    t = b / a
    dt = (eb + abs(t) * ea) / (abs(a) - ea)
    return a, t, dt


def assess(data, prior):
    home, _ = read(data, "AA")
    assert digest(WORDS) == prior["source_sha256"][WORDS.name]
    cal = json.loads(WORDS.read_bytes())
    readings = []
    for key, panel in prior["panels"].items():
        # Three local homes, preset calibration and four word rates only.
        inv = np.linalg.inv(cal["fields"][key]["four_rows"])
        x = np.array(panel["input_words_and_calibration"])[:, :4] @ inv.T
        m = x[:, 0]
        dm = abs(inv[0]).sum() * WORD_ERROR
        for frame in panel["chart_checks"]:
            u = np.array(frame["delay_ratios"])
            for j, i in PAIRS:
                v = (x[j, 1:] - x[i, 1:]) / (m[j] - m[i])
                center = m[i] * v - x[i, 1:]
                assert np.linalg.norm(v) < 0.708
                assert (
                    np.max(abs(m[i] * (x[j, 1:] + center) - m[j] * (x[i, 1:] + center)))
                    < 1e-12
                )
                err = dm * (1 + m[i] / m[j]) / (m[j] - dm)
                readings.append(
                    (key, frame["anchors"], j, i, u[i] / u[j], m[i] / m[j], err)
                )
    ratios = np.r_[[row[4] for row in readings], np.exp(-2 * np.pi * TICKS)]
    settings, gaps = windows(home, ratios)
    op, err = cross(data)
    reference = measures(op, err, settings.pop("start"))
    scale, zero, dzero = (z[0] for z in reference)
    target = {}
    for title, f in settings.items():
        response, t, dt = measures(op, err, f)
        q = t / zero
        dq = (dt + abs(q) * dzero) / (abs(zero) - dzero)
        target[title] = {
            "age_ratio": q,
            "read_error": dq,
            "first_moment_ratio": response / scale,
        }
    scan = target["both"]["age_ratio"][len(readings) :]
    error = target["both"]["read_error"][len(readings) :]
    assert (np.diff(scan) < -error[:-1] - error[1:]).all()
    out = []
    for row, (name, anchors, j, i, expected, word_ratio, dw) in enumerate(readings):

        def values(title, row=row):
            return {k: v[row] for k, v in target[title].items()}

        above = np.flatnonzero(scan - error > word_ratio + dw)
        below = np.flatnonzero(scan + error < word_ratio - dw)
        bracket = (
            [TICKS[above[-1]], TICKS[below[0]]] if len(above) and len(below) else None
        )
        out.append(
            {
                "field": name,
                "anchors": anchors,
                "cuts": [j, i],
                "expected": expected,
                "modular_interval": -np.log(expected) / (2 * np.pi),
                "word_ratio": word_ratio,
                "word_ratio_error": dw,
                "grid_bracket": bracket,
                "remote": values("both"),
                "opposite": values("reverse"),
                "one_window": values("outer_only"),
            }
        )
    return {
        "window_gaps": gaps,
        "grid_step": 1 / 1024,
        "grid_ratios": scan.tolist(),
        "grid_error": float(max(error)),
        "idle_first_moment": scale,
        "idle_sweep_marker": zero,
        "idle_marker_error": dzero,
        "home_lag_one_imaginary": home[1].imag,
        "remote_lag_two_imaginary": read(data, "AB")[0][2].imag,
        "rows": out,
    }


def make():
    raw = json.loads(INPUT.read_bytes())
    prior = json.loads(PRIOR.read_bytes())
    assert digest(MANIFEST) == raw["manifest_sha256"] == prior["manifest_sha256"]
    return {
        **{
            k: raw[k]
            for k in (
                "manifest_sha256",
                "release",
                "run",
                "seed",
                "first_taps",
                "writes_per_sweep",
            )
        },
        "signs_sha256": digest(INPUT),
        "cuts_sha256": digest(PRIOR),
        "remote_sign_error": SIGN_ERROR,
        "word_rate_error": WORD_ERROR,
        "scope": "Timing ratios of signed moments at fixed clock calibration. No single-particle passage is observed.",
        **assess(raw["probabilities"], prior),
    }


def clean(obj):
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [clean(x) for x in obj]
    if isinstance(obj, (np.floating, float)):
        return float(f"{obj:.10g}")
    return obj


if __name__ == "__main__":
    print(json.dumps(clean(make()), indent=1))
