"""Compare a dipole-calibrated shell with the integrated electrical phase."""

from dataclasses import dataclass
from pathlib import Path
from math import log
import json

import numpy as np

from ...chime import sphere
from ..passage import phase, read, settle
from ..radial import project
from ..turnaround import forecast

HERE = Path(__file__).parent
PAD = read.PAD
LIMIT = log(200)
DEPTH = 14
CALIBRATION = phase.HERE / "calibration.json"
CHECK_AT = (0.0, 0.871, 1.0)


def transfer(nu, s):
    """Column per radius. At the centre use the normalized limit, including 0**0."""
    s = np.atleast_1d(s)
    if not np.all((s >= 0) & (s <= 1)) or nu[0] != 1 or np.any(nu < 1):
        raise ValueError("invalid radius or spectrum")
    return (nu[:, None] + 1) / 2 * s ** (nu[:, None] - 1)


def coefficients(info, rows, frame):
    """Contract cumulative charges with each hand's change of address per write."""
    v, lam, _, _, starts, _, _, _ = frame
    closes = sphere._codes(info)[:, 2::3].T.astype(int) // 3 % 3
    delta = closes - info["initial_loads"]
    if delta.sum(axis=1).any():
        raise ValueError("nonconserving comparison")
    levels = (delta @ v / lam).cumsum(axis=0) * (5 / 18)
    # At write t the latest contributing close has label t - 1.
    out = []
    for r in rows:
        sites = r["closes"]
        changes = v[sites[1:-1]] - v[sites[2:]]
        modal = (changes * levels[: r["t"] - 1]).sum(0)
        out.append(np.add.reduceat(modal, starts))
    return np.stack(out)


@dataclass
class Hand:
    base: np.ndarray
    interference: np.ndarray
    weight: np.ndarray
    gain: np.ndarray
    nu: np.ndarray

    def positive(self, angle):
        # The reference sequence already contains the unit longitudinal phase.
        delta = angle - self.weight.sum(1)[:, None]
        return (
            self.base[:, None] + (self.interference[:, None] * np.exp(1j * delta)).real
        )


def predict(info, tape, rows, frame):
    """No hand answers. All terms except the longitudinal angle stay fixed."""
    if "seed" in info:
        raise ValueError("expected filtered delivery")
    g, se, old, _ = phase.exposure(info, tape)
    weight = coefficients(info, rows, frame)
    earlier = np.array([phase.angles(r, old)[0] for r in rows])
    np.testing.assert_allclose(weight.sum(1), earlier, rtol=0, atol=1e-9)
    base, interference = [], []
    for r, seq in zip(rows, forecast.transforms(info, tape, rows), strict=True):
        state = forecast.field.RESET
        for _, gate, _ in seq:
            state = gate @ state
        a, b = state[0], (-1j if r["j"] % 2 else 1) * state[3]
        base.append((abs(a) ** 2 + abs(b) ** 2) / 2)
        interference.append(a * b.conjugate())
    return Hand(
        np.array(base), np.array(interference), weight, np.full(len(rows), g), frame[6]
    ), se


class Comparison:
    def __init__(self, hand, signs, unit=False):
        self.hand = hand
        self.signs = np.asarray(signs)[:, None]
        self.terms = hand.weight if unit else hand.weight * hand.gain[:, None]
        reference = self.chance(self.terms.sum(1)[:, None])
        if not np.isin(self.signs, [-1, 1]).all() or not (reference > PAD).all():
            raise ValueError("missing sign or unresolved reference probability")
        self.numerator = np.log(reference - PAD).sum()

    def chance(self, angle):
        p = self.hand.positive(angle)
        return np.where(self.signs > 0, p, 1 - p)

    def score(self, s):
        angles = self.terms @ transfer(self.hand.nu, s)
        return self.numerator - np.log(self.chance(angles) + PAD).sum(0)

    def bounds(self, left, right):
        """Enclose the log ratio even when a fractional power has unbounded slope."""
        a, b = [transfer(self.hand.nu, z) for z in (left, right)]
        centre = self.terms @ ((a + b) / 2)
        radius = abs(self.terms) @ ((b - a) / 2)
        error = abs(self.hand.interference[:, None]) * np.minimum(2, radius)
        p = self.chance(centre)
        high = np.minimum(1, p + error)
        low = np.maximum(0, p - error)
        return (
            self.numerator - np.log(high + PAD).sum(0) - PAD,
            self.numerator - np.log(low + PAD).sum(0) + PAD,
        )

    def enclose(self):
        # Discard only excluded intervals. Keep all aliases including boundary points.
        left, right = np.array([0.0]), np.array([1.0])
        covered, unknown = [], []
        smallest = np.inf
        tested = 0
        for level in range(DEPTH + 1):
            lo, hi = self.bounds(left, right)
            tested += len(lo)
            if not (lo <= hi).all():
                raise ArithmeticError("invalid enclosure")
            inside = hi <= LIMIT
            covered.extend(zip(left[inside], right[inside]))
            split = (lo <= LIMIT) & ~inside
            if level == DEPTH:
                unknown.extend(zip(left[split], right[split]))
                split[:] = False
            smallest = min(smallest, float(np.min(lo[~split], initial=np.inf)))
            if not split.any():
                break
            a, b = left[split], right[split]
            mid = (a + b) / 2
            left, right = np.r_[a, mid], np.r_[mid, b]
        # 0.871 is a descriptive witness chosen after inspecting the outer sets.
        radii = [0.0, 0.5, 0.871, 0.9, 1.0]
        values = self.score(radii)
        return dict(
            boxes=tested,
            inside=merge(covered),
            possible=merge(covered + unknown),
            global_lower=smallest,
            excluded=not (covered or unknown),
            examples=[
                dict(radius=s, log=float(z)) for s, z in zip(radii, values, strict=True)
            ],
        )


def merge(intervals):
    out = []
    for lo, hi in sorted(intervals):
        if out and out[-1][1] == lo:
            out[-1][1] = float(hi)
        else:
            out.append([float(lo), float(hi)])
    return out


def panel(keys, earlier):
    from . import verify

    data, signs, stats = [], [], {}
    for key in keys:
        info, tape, outcomes = settle.read(key, phase.ROOT, True)
        rows = read.select(info, tape["lab"])
        mesh = (info["faces"], info["neighbors"])
        if not data:
            shared = mesh
            frame = project.frame(info)
            second = project.frame(info, check=True)
        if mesh != shared:
            raise ValueError("different angular calibration")
        h, se = predict(info, tape, rows, frame)
        check = verify.edge_sum(info, tape, rows, second)
        np.testing.assert_allclose(frame[6], second[6], rtol=0, atol=1e-9)
        error = float(abs(check - h.weight).max())
        raw = h.weight.sum(1)
        p = h.positive(np.column_stack((raw * h.gain, raw)))
        expected = earlier[key]
        np.testing.assert_allclose(
            [h.gain[0], se], [expected["gain"], expected["se"]], rtol=0, atol=1e-9
        )
        for r, ref in zip(rows, expected["rows"], strict=True):
            if any(r[k] != ref[k] for k in ("origin", "t", "j", "q")):
                raise ValueError("release mismatch")
        ref = np.array([[r["p"], r["nominal"]] for r in expected["rows"]])
        err = float(abs(p - ref).max())
        full = verify.direct(info, tape, rows, second, h.gain[0], CHECK_AT)
        prediction = h.positive((h.weight * h.gain[:, None]) @ transfer(h.nu, CHECK_AT))
        matrix_error = float(abs(prediction - full).max())
        if error > 1e-8 or err > PAD or matrix_error > PAD:
            raise ArithmeticError("forecast mismatch")
        stats[key] = dict(
            n=len(rows),
            gain=float(h.gain[0]),
            se=se,
            modal_error=error,
            reference_error=err,
            matrix_error=matrix_error,
        )
        events = [(r["t"] - 1, r["j"]) for r in rows]
        if len(set(events)) != len(rows):
            raise ValueError("duplicate sign")
        data.append(h)
        signs.extend(int(outcomes[e]) for e in events)

    def stack(attr):
        return np.concatenate([getattr(h, attr) for h in data])

    hand = Hand(
        *(stack(k) for k in ("base", "interference", "weight", "gain")), frame[6]
    )
    return dict(
        n=len(signs),
        starts=stats,
        modes=len(frame[6]),
        dipole=frame[7]["lambda1"],
        calibrated=Comparison(hand, signs).enclose(),
        unit=Comparison(hand, signs, True).enclose(),
    )


def report():
    keys = list(settle.cases(phase.ROOT, True))
    earlier = json.loads(CALIBRATION.read_bytes())
    if keys != list(earlier):
        raise ValueError("wrong starts")
    return dict(
        plan=settle.digest(HERE / "PLAN.md"),
        calibration=settle.digest(CALIBRATION),
        observations=settle.digest(phase.ROOT / "hashes.json"),
        threshold=LIMIT,
        depth=DEPTH,
        measured_matrix_radii=list(CHECK_AT),
        panels={
            k: panel([x for x in keys if x.startswith(k)], earlier)
            for k in ("L3", "L2")
        },
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
