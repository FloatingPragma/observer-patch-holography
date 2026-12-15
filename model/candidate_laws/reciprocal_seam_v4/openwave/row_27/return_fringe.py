"""Two coherent launch times and V's bounded first-return clock."""

from fractions import Fraction
import json
from math import atan2
from pathlib import Path

import numpy as np

from ... import charts
from ..row_26 import return_clock as rc
from ..row_26 import two_units as units

OUT = Path(__file__).with_suffix(".json")
PHASES = (1, -1, 1j, -1j)
CAP = 514


def pulse_effects(u):
    """Lift the same sweep to 27 colours and pulse only V at its third write."""
    perms = np.array(
        [
            np.eye(27)
            .reshape((3,) * 6)
            .transpose(*(tuple(i - 1 for i in p) + (3, 4, 5)))
            .reshape(27, 27)
            for p in rc.ORDERS
        ]
    )
    # The column for 123 in each input slot determines its permutation sum.
    sweep = np.einsum("api,pjk->ajik", u[:, ::6].reshape(4, 6, 4), perms)
    sweep = sweep.reshape(108, 108)
    eye, y, x, xy, yx, w = perms
    # Only the sum of the two cycle matrices is used.
    symmetric = (eye + x + y + w + xy + yx) / 6
    alternating = (eye - x - y - w + xy + yx) / 6
    sectors = np.stack(
        [symmetric / 10, (eye - symmetric - alternating) / 16, alternating]
    )
    plus, other = [
        np.linalg.matrix_power(charts.pulse(k, np.pi / 6)[:3, :3], 3) for k in (0, 3)
    ]
    rows = []
    for pulse in (plus, plus.conj().T, plus @ other):
        paths = sweep[:, -27:].copy()
        paths[:-27] = np.kron(eye, pulse) @ paths[:-27]
        times = []
        for _ in range(2, 6):
            paths = sweep @ paths
            out = paths[-27:]
            times.append(out.conj().T @ out)
            paths[-27:] = 0
        rows.append([times[0], 6 * eye - sum((4 - j) * a for j, a in enumerate(times))])
    return np.einsum("abij,kji->kba", rows, sectors).real


def pulse_records(u):
    effects = pulse_effects(u)
    return {
        name: np.einsum(
            "k,kba->ba", units.doors.BLANK + z * units.doors.SWITCH, effects
        )
        for name, z in rc.ARMS.items()
    }


def isolate(values):
    """Recover the occupied-vacant cross term from three local pulse means."""
    a, b, c = values
    return 1.5 * ((3 * a - b) / 2 - c) + 0.75j * (b - a)


def records(u, cap=CAP):
    """First hits after a controlled start, one launch per trial. Cap late trials."""
    p = np.eye(len(u))[:, rc.SPLIT :]
    a = u @ p
    eye = np.eye(len(u))
    # On the miss branch early is away, late is at V. Erase the branch bit.
    early = (eye - p @ p.T) @ a
    first = p.T @ a
    tables = {}
    for phase in PHASES:
        state = (p + phase * early) / np.sqrt(2)
        hits = [first.conj().T @ first / 2]
        for _ in range(1, cap):
            state = u @ state
            hit = state[rc.SPLIT :]
            hits.append(hit.conj().T @ hit)
            state[rc.SPLIT :] = 0
        tail = state.conj().T @ state
        assert np.max(abs(sum(hits) + tail - np.eye(len(first)))) < 2e-13
        tables[phase] = np.array([*hits, tail])
    return tables


def harmonic(values):
    a, b, c, d = values
    return (a - b - 1j * (c - d)) / 2


def read(tables, z):
    """Give the last bin (still running) the cap score, including all attempts."""
    return read_weight(tables, rc.weight(z))


def read_weight(tables, weight):
    hits = np.array([np.einsum("nij,ji->n", tables[p], weight).real for p in PHASES])
    cap = hits.shape[1] - 1
    delay = hits @ np.minimum(np.arange(1, cap + 2), cap) - 0.5
    return hits, delay


def two_drives(u, tables):
    """On uniformly permuted slots, move both timing and its normalization."""
    pulses = pulse_effects(u)
    orders = units.doors.sectors()

    def fringe(p):
        x, y = np.einsum("k,kba->ba", p, pulses)
        hits, delay = read_weight(tables, np.einsum("k,kij->ij", p, orders))
        return np.array([isolate(x), harmonic(hits[:, 1])]), np.array(
            [isolate(y), harmonic(delay)]
        )

    blank = units.doors.BLANK
    x, y = fringe(blank)
    out = {}
    for name, dx, dw in [("binary", 1, -1), ("ternary", 0, Fraction(10, 3))]:
        dp = np.array(units.sectors(dx, dw) * units.STRENGTH, dtype=float).ravel()
        hi, lo = fringe(blank + dp), fringe(blank - dp)
        dx0, dy0 = [(a - b) / 2 for a, b in zip(hi, lo, strict=True)]
        slopes = ((dy0 - (y / x) * dx0) / x).imag
        assert all(
            np.min(abs(a)) > 0.131 and np.max(abs(b / a)) < 6.1 for a, b in (hi, lo)
        )
        out[name] = dict(
            slopes=slopes.round(12).tolist(),
            high_minus_low=(hi[1] / hi[0] - lo[1] / lo[0]).imag.round(12).tolist(),
            reference_motion=abs(dx0).round(12).tolist(),
        )
    return out


def report():
    homes, _, _ = rc.registration()
    u = rc.ordered_gate()
    tables = records(u)
    local = pulse_records(u)

    def rounded(values):
        return [round(float(x), 10) + 0.0 for x in values]

    def parts(v):
        return rounded([v.real, v.imag])

    groups = {}
    raw = {}
    signs = {}
    for name, z in rc.ARMS.items():
        hits, delay = read(tables, z)
        raw[name] = delay
        second = harmonic(hits[:, 1])
        ratio = harmonic(delay) / second
        pulse, clock = local[name]
        signs[name] = (isolate(clock) / isolate(pulse)).imag
        groups[name] = dict(
            local_second=rounded(pulse),
            local_clock=rounded(clock),
            local_ratio=parts(isolate(clock) / isolate(pulse)),
            second=rounded(hits[:, 1]),
            fourth=rounded(hits[:, 3]),
            delay=rounded(delay),
            normalized_delay=parts(ratio),
            argument=round(atan2(ratio.imag, ratio.real), 10),
        )
    derivative = 6 * (raw["selected"] - raw["remaining"])
    slope = 6 * (signs["selected"] - signs["remaining"])
    matched = json.loads(rc.matched.OUT.read_bytes())
    assert matched["manifest_sha256"] == rc.matched.n.reg.DIGEST
    return dict(
        release=rc.matched.n.reg.RELEASE,
        manifest_sha256=rc.matched.n.reg.DIGEST,
        homes=dict(zip("IGHV", homes, strict=True)),
        local_settings=["0+", "0-", "0+3+"],
        local_slope=round(slope, 10),
        two_drives_local_then_delayed=two_drives(u, tables),
        phase=["1", "-1", "i", "-i"],
        cap_sweeps=CAP,
        calibration=parts(second),
        groups=groups,
        scope="Three local settings, then two controlled launch times. V counts sweeps of three writes.",
        local_sign_high_minus_low={
            key: round(float(Fraction(val["high_minus_low"]["switch"][0])) * slope, 10)
            for key, val in matched["trials"].items()
        },
        predicted_high_minus_low={
            key: rounded(
                float(Fraction(val["high_minus_low"]["switch"][0])) * derivative
            )
            for key, val in matched["trials"].items()
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
