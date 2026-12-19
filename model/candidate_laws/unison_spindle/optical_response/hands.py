"""Test a common optical duration against age-one hand signs on both deliveries."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtri

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from ...unison_weave.law import TEST
from .. import clock
from ..reunion_clock import compare
from ..reunion_stock import read
from ..wall_clock import replication
from .impulse import launches

HERE = Path(__file__).parent
WIDTH = 24
ERROR = 1e-7
PANEL = ("all", "crossed", "destination", "source", "selected")
FORMS = ("root", "linear")
ALPHA = 0.005
Z = -float(ndtri(ALPHA / (2 * 180 * (WIDTH - 1))))
BINS = np.linspace(0, 3, 61)
FINE = np.linspace(0, 3, 301)
# Direct tests per history or pool and scale bins on the pools only.
CUT = float(np.log((200 * len(PANEL) * len(FORMS) + 2 * 360 * len(FORMS)) / ALPHA))
FREQ = np.array([0.0, clock.LOW, clock.LOW * clock.RHO])


def stiffness(rate):
    """One read per corner. The trace bounds place the ideal mean in [-1,1]."""
    k = ((2 / 15) * rate[:, :, 0] + (3 / 10) * rate[:, :, 2]).mean(1)
    se = np.sqrt((97 / 300) / rate.shape[1])
    lo, hi = np.maximum(-1, k - Z * se), np.minimum(1, k + Z * se)
    if np.any(lo > hi):
        raise ValueError("measurement contradicts trace range")
    return k, float(se), lo, hi


def design(info, contrast):
    """Forecast the three coefficients without looking at a sign or a loop meter."""
    m = reader.layout(info)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(m.pair, mesh.ends)
    codes = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    n = min(info["passes"], WIDTH)
    ask = (codes[:, :n] // 27 != codes[:, :n] // 3 % 3).any(2).T
    last = (m.slot == 2).all(1)
    first, edge, _ = launches(m, read.words(info, m))
    use = first + 2 <= n
    selected = np.zeros_like(ask)
    selected[first[use, None] + 1, m.pair[edge[use]]] = True
    start = np.zeros((5, 3), complex)
    start[:3, 0] = clock.AXIS @ reader.RESET[:3]
    start[:3, 1] = reader.RESET[:3] - start[:3, 0]
    start[3:, 2] = reader.RESET[3:]
    rows = []
    launch = np.zeros(m.n, bool)
    predicted = []
    for t in range(n):
        z = contrast[t] / np.sqrt(12)
        pulse = reader.pulses(ports.H[m.port], z)
        if t == 0:
            link = pulse
            field = np.zeros_like(link)
        word = codes[m.pair[:, 0], t, m.slot[:, 0]]
        odd = ((word // 27 + word // 9 % 3) % 2) == 1
        gain = word // 3 % 3 - word // 27
        assert np.array_equal(
            word // 3 % 3, (word // 27 + word // 9 % 3) // 2 + odd * (z > 0)
        )
        swap = odd & (gain != 0)
        loops, gradient = mesh.evaluate(link)
        if t:
            # Conditional prediction from the recorded settings. Neither the
            # measured real traces nor the hand signs enter this calculation.
            traces = connection.channels(loops)
            predicted.append(
                float(np.mean((2 / 15) * traces[:, 0] + (3 / 10) * traces[:, 2]))
            )
            # Only previously reset origins are eligible. The other columns
            # are zero and can never supply a selected answer.
            hand = ask[t - 1, :, None, None] * start
            source = np.arange(m.n)
            crossed = np.zeros(m.n, bool)
            for ids in m.visits:
                i, j = m.pair[ids].T
                hand[i] = pulse[ids] @ hand[i]
                hand[j] = connection.adj(pulse[ids]) @ hand[j]
                active = ids[swap[ids]]
                a, b = m.pair[active].T
                source[a], source[b] = source[b], source[a]
                crossed[a] = crossed[b] = True
                hand[a], hand[b] = (
                    connection.adj(link[active]) @ hand[b],
                    link[active] @ hand[a],
                )
            dest = np.flatnonzero(ask[t] & ask[t - 1, source])
            src = source[dest]
            amp = np.einsum("ij,ijk->ik", TEST[dest % 2].conj(), hand[dest])
            rows.append(
                dict(
                    t=np.full(len(dest), t),
                    dest=dest,
                    src=src,
                    amp=amp,
                    crossed=crossed[dest],
                    destination=launch[dest],
                    source=launch[src],
                    selected=selected[t, dest],
                )
            )
        launch = np.zeros(m.n, bool)
        launch[m.pair[last & odd].ravel()] = True
        if t + 1 < n:
            link, field = mesh.step(link, field, gain, gradient)
    return (
        ask,
        {k: np.concatenate([r[k] for r in rows]) for k in rows[0]},
        np.array(predicted),
    )


def observe(job):
    pin, info, tape, signs = compare.delivered(job)
    ask, data, predicted = design(info, (tape["lo"][:WIDTH] - tape["hi"][:WIDTH]))
    np.testing.assert_array_equal(ask, signs[:WIDTH] != 0)
    k, se, lo, hi = stiffness(tape["rate"][1:WIDTH])
    i = data["t"] - 1
    observed = signs[data["t"], data["dest"]]
    assert np.isin(observed, [-1, 1]).all()
    valid = hi[i] > 0
    data.update(
        low=np.maximum(0, lo[i]), high=hi[i], plus=observed > 0, calibrated=predicted[i]
    )
    summary = dict(
        means=k.tolist(),
        calibrated=predicted.tolist(),
        se=se,
        nonpositive=(np.flatnonzero(hi <= 0) + 2).tolist(),
        signs_omitted=int((~valid).sum()),
    )
    return job[1], pin, summary, {key: val[valid] for key, val in data.items()}


def chance(amp, time):
    return (
        abs(
            amp[:, 0]
            + amp[:, 1] * np.exp(-1j * FREQ[1] * time)
            + amp[:, 2] * np.exp(-1j * FREQ[2] * time)
        )
        ** 2
    )


def envelope(amp, lo, hi, cells=16):
    """Include every probability between knots using a second derivative bound."""
    if np.any(hi < lo) or np.any(lo < 0):
        raise ValueError("bad time range")
    i, j = np.triu_indices(3, 1)
    curvature = 2 * (np.abs(amp[:, i] * amp[:, j]) * (FREQ[i] - FREQ[j]) ** 2).sum(1)
    h = (hi - lo) / cells
    least = most = chance(amp, lo)
    for k in range(1, cells + 1):
        p = chance(amp, lo + k * h)
        least = np.minimum(least, p)
        most = np.maximum(most, p)
    allowance = ERROR + curvature * h * h / 8
    return np.maximum(0, least - allowance), np.minimum(1, most + allowance)


def evidence(p, lower, upper, plus):
    """Nearest admissible sign probability makes the ratio safe for the whole interval."""
    if np.any(upper < lower):
        raise ValueError("bad probability range")
    q = np.clip(p, lower, upper)
    a = np.log(p / q)
    b = np.log((1 - p) / (1 - q))
    return np.column_stack(
        (q != p, np.where(plus, a, b), p * a + (1 - p) * b, p * (1 - p) * (a - b) ** 2)
    )


def stats(data, form, left=1.0, right=1.0, cells=16):
    low, high = data["low"], data["high"]
    if form == "root":
        low, high = np.sqrt(low), np.sqrt(high)
    elif form != "linear":
        raise ValueError(form)
    p = np.clip(chance(data["amp"], 1), 1e-12, 1 - 1e-12)
    return evidence(
        p, *envelope(data["amp"], left * low, right * high, cells), data["plus"]
    )


def direct(data):
    out = {}
    for label in PANEL:
        use = np.ones(len(data["plus"]), bool) if label == "all" else data[label]
        out[label] = dict(
            n=int(use.sum()),
            plus=int(data["plus"][use].sum()),
            predicted=float(chance(data["amp"][use], 1).sum()),
        )
    for form in FORMS:
        scores = stats(data, form)
        for label in PANEL:
            out[label][form] = (
                (scores if label == "all" else scores[data[label]]).sum(0).tolist()
            )
    return out


def profile(data, *, conditional=False):
    bins = BINS
    if conditional:
        expected = data["calibrated"]
        if np.any(expected <= ERROR):
            raise ValueError(
                "positive calibrated stiffness required for this comparison"
            )
        data = dict(data, low=expected - ERROR, high=expected + ERROR)
        bins = FINE
    return {
        form: [
            float(stats(data, form, a, b, 2 if conditional else 16)[:, 1].sum())
            for a, b in zip(bins[:-1], bins[1:], strict=True)
        ]
        for form in FORMS
    }


def run(data, extra, large):
    cases, pins, raw = {}, {}, {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for key, pin, summary, entries in pool.map(
            observe, read.jobs(data, extra, large)
        ):
            if key in cases:
                raise ValueError("duplicate history")
            if pin is not None:
                pins[key] = pin, None
            cases[key] = dict(**summary, panels=direct(entries))
            raw[key] = entries
            print(key, len(entries["plus"]), flush=True)
    replication.combine(pins, lambda z: len(z))
    expected = json.loads((read.HERE / "read.json").read_bytes())["cases"]
    if cases.keys() != expected.keys() or len(cases) != 180:
        raise ValueError("wrong archive")
    levels = {}
    for level in ("L2", "L3"):
        entries = [row for key, row in raw.items() if key.startswith(level)]
        pooled = {k: np.concatenate([r[k] for r in entries]) for k in entries[0]}
        levels[level] = dict(
            panels=direct(pooled),
            scales=profile(pooled),
            conditional_scales=profile(pooled, conditional=True),
        )
        print(level, levels[level]["panels"], flush=True)
    return dict(
        z=Z,
        threshold=CUT,
        error=ERROR,
        bins=BINS.tolist(),
        fine=FINE.tolist(),
        levels=levels,
        cases=cases,
    )


if __name__ == "__main__":
    out = run(**vars(read.parser().parse_args()))
    (HERE / "hands.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
