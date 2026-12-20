"""An observer tests the static point interpretation of its own crossings."""

import json
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from ...unison_tally.meters import require, OPEN, OTHER
from ...unison_return_field.replay import delivered
from ..inverse import Band, obs
from .law import WIDTH, LAW, settings, PANELS

U = 1000000


def phases(z, sign):
    # Inputs are the two meter quadratures in millionths. A component
    # rounds by less than .501 millionths. Enlarge the angular errors.
    require(np.max(abs(np.abs(z) - U)) < 2, "unit tap")
    # Use chords instead of the phase differences of the flight reader.
    chord = abs(np.diff(z / U))
    require((chord < 1.01).all(), "branch")
    mid = 2 * np.arcsin(chord / 2)
    require(np.all(sign * (z[1:] * np.conj(z[:-1])).imag > 0), "direction")
    require(np.min(mid) > 4.3e-6, "resolved advance")
    return mid


def visit(stack):
    # Each row begins with a local mark, totals, three incoming hits
    # and three sets of 26 readings. Nothing outside this home enters.
    r = stack[:, 6:-18].reshape(4, 3, 26)
    touches = stack[:, 3:6]
    if not np.all(r[:, :, 10].sum(axis=1) == U):
        return
    a, p, b, c = np.argmax(r[:, :, 10], axis=1)
    if a == p or p != b or c == p:
        return
    count = np.eye(3, dtype=int) * U
    if not np.array_equal(touches[1:], [count[a], np.zeros(3), count[p]]):
        return
    if not np.array_equal(
        r[1:, :, 0], [count[a] + count[p], count[p], count[p] + count[c]]
    ):
        return
    if r[1:, :, 9].any():
        return
    entries = r[np.arange(4), [a, p, p, c]]
    if np.min(np.minimum(entries[:, 8], U - entries[:, 8])) < 10:
        return
    legs = r[[1, 1, 2, 3, 3], [a, p, p, p, c]]
    if min(-legs[0, 2], legs[1, 2], abs(legs[2, 2]), -legs[3, 2], legs[4, 2]) < 100:
        return
    if min(legs[:, 1]) < 100:
        return
    require(legs[2, 1] == U, "single span")
    q = int(np.sign(int(legs[0, 2]) * int(legs[0, 3])))
    require(abs(q) == 1 and np.all(legs[:, 3] == q * legs[:, 2]), "current")
    require(np.max(abs(legs[:, 14] - legs[:, 15] - legs[:, 3])) <= 1, "voltage")
    require(np.max(abs(r[1:, :, 1].sum(axis=1) - U)) <= 1, "span")
    require(abs(legs[1:4, 2].sum()) <= 1, "return")
    require((stack[:, 2] == q * stack[:, 1]).all(), "resident")
    taps = stack[:, -12:].reshape(4, 3, 4)[np.arange(4), [a, p, p, c]]
    second = phases(taps[:, 0] + 1j * taps[:, 1], 1)
    first = phases(entries[:, 12] + 1j * entries[:, 13], -1)
    return int(p), q, legs[1:4, 1] / U, legs[1:4, 2] / U, first, second


def margin(times, phase):
    # Round up the sum of both edge durations and the middle angle.
    # An entire observed span gives a lower bound for any fixed rate.
    rest = times[0] + times[2] + 1.01e-6
    fraction = (phase[1] + 4.3e-6) / (max(phase) - 4.3e-6)
    return 1 - fraction * fraction - rest * rest


def intervals(phi, theta, fringes):
    # Within one span all pieces have the same transverse factor.
    total = sum(fringes)
    scale = obs(theta, 4.3e-6) / (2 * obs(phi, 4.3e-6) * total).root()
    return [scale * v for v in fringes]


def distance(duration, interval):
    return (duration * duration - interval * interval).root()


def outer(past, future, incoming, departing):
    # Neither the fine timer nor a reading from the middle leg enters.
    def remaining(transfer, interval):
        x = obs(transfer)
        return 1 - (x * x + interval * interval).root()

    out = remaining(incoming, past[0])
    back = remaining(departing, future[1])
    return distance(back, future[0]) - distance(out, past[1])


def reconstruct(bank, phi, theta, p):
    def fringe(s, k):
        a, b = bank[s, k, 4:6] / U
        return obs(a) - obs(b)

    a, b = np.argmax(bank[[0, 3], :, 10], axis=1)
    past = intervals(phi[0], theta[0], [fringe(1, a), fringe(1, p)])
    future = intervals(phi[2], theta[2], [fringe(3, p), fringe(3, b)])
    blind = outer(past, future, bank[1, a, 2] / U, bank[3, b, 2] / U)
    return past[1], future[0], blind


def check(block, phi, theta, times, share, p, counts):
    bank = block[:, 6:-18].reshape(4, 3, 26)
    past, future, blind = reconstruct(bank, phi, theta, p)
    timed = distance(obs(times[2]), future) - distance(obs(times[0]), past)
    a, b = bank[2, p, 4:6] / U
    (middle,) = intervals(phi[1], theta[1], [obs(a) - obs(b)])
    center = distance(Band(1), middle)
    raw = distance(Band(1), obs(theta[1], 4.3e-6))

    def overlaps(band, target):
        return band.l <= target + 1e-6 and band.h >= target - 1e-6

    require(overlaps(center, abs(share)), "middle transfer")
    require(overlaps(timed, share), "outer transfer")
    require(overlaps(blind, share), "untimed transfer")
    counts["mid"] += int(center.width() <= 0.01)
    counts["miss"] += int(not overlaps(raw, abs(share)))
    counts["outer"] += int(timed.width() <= 0.01)
    counts["signed"] += int(not timed.admits(0))
    counts["tie"] += int(timed.width() <= 0.01 and center.width() <= 0.01)
    counts["untimed"] += int(blind.width() <= 0.01)
    counts["signed_untimed"] += int(not blind.admits(0))
    return dict(
        middle=center.values(),
        outside=timed.values(),
        untimed=blind.values(),
        guide=middle.values(),
        raw=raw.values(),
    )


def read(info, tape, name, arm):
    lab = tape["lab"]
    rows, n = lab.shape[:2]
    c = Counter()
    best = None
    for home in range(n):
        bank = lab[:, home, -WIDTH:].astype(np.int64)
        bank = bank[bank[:, 0] > 0]
        bank = bank[np.argsort(bank[:, 0])]
        unit = int(lab[:, home, OTHER].max() - lab[:, home, OPEN].max())
        if len(bank) < 4:
            continue
        require(unit > 0 and (np.diff(bank[:, 0]) == unit).all(), "marks")
        arrivals = np.any(bank[:, 3:6] > 0, axis=1)
        for k in np.flatnonzero(arrivals[1:-2] & ~arrivals[2:-1] & arrivals[3:]):
            c["considered"] += 1
            window = bank[k : k + 4]
            seen = visit(window)
            if seen is None:
                continue
            p, q, t, x, phi, theta = seen
            c["clean"] += 1
            repair = check(window, phi, theta, t, x[1], p, c)
            c["minus" if q < 0 else "plus"] += 1
            require(abs(x[1]) <= t[0] + t[2] + 2e-6, "guide")
            # At the fixed unit rate, test even a straight line with changing speed.
            c["unit_straight"] += int(1 - theta[1] - 4.3e-6 > t[0] + t[2] + 1.01e-6)
            c["unit"] += int(
                1 - (theta[1] + 4.3e-6) ** 2 > (t[0] + t[2] + 1.01e-6) ** 2
            )
            margins = [float(margin(t, z)) for z in (phi, theta)]
            if min(margins) > 1e-10:
                c["free"] += 1
                trial = dict(
                    repair=repair,
                    home=home,
                    port=p,
                    marks=window[:, 0].tolist(),
                    q=q,
                    times=t.tolist(),
                    share=x.tolist(),
                    first=phi.tolist(),
                    second=theta.tolist(),
                    margins=margins,
                )
                if best is None or min(margins) > min(best["margins"]):
                    best = trial
    return dict(rows=rows, counts=dict(c), best=best), {}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    pins = json.loads(Path(__file__).with_name("manifests.json").read_bytes())
    for panel in sys.argv[2:] or PANELS:
        for name in ("spindle", "loom"):
            fingerprint = sha256(
                (root / panel / name / "manifest.json").read_bytes()
            ).hexdigest()
            print(
                panel,
                name,
                fingerprint,
                "original" if fingerprint == pins[panel][name] else "different replay",
                flush=True,
            )
        data = {}
        for name, key, spec, a, b in delivered(
            root / panel, LAW, settings(panel), read
        ):
            print(name, key, a.get("counts"), flush=True)
            data[name + key] = a
        (root / panel / "triangles.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
