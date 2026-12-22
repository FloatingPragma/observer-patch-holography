"""Outcome likelihoods for the two hands followed without a reset through settlement."""

import json
from math import sqrt, pi
import numpy as np
from ...chime import ports
from ...unison_loom import balance, reader
from ...unison_reply import packet, front
from ..belt import clock, interval_runs, runs as belt
from . import phase_math

GAP = 163
TESTS = (
    "nominal",
    "stop",
    "lose",
    "add",
    "single",
    "bare",
    "no_exchange",
    "fair",
    "no_cut",
)


def layout(info, tape):
    """Extract each full link angle from earlier recorded gains, never later signs."""
    z = (tape["lo"] - tape["hi"]) / sqrt(12)
    np.testing.assert_allclose(abs(z[0]), 2 * pi, atol=1e-11, rtol=0)
    m = reader.layout(info)
    d = balance.design(info)[0]
    c = balance.loops(info, d)
    w = front._words(info)
    f = front._gains(m, w, tape["lab"])
    lookup = {tuple(pair): e for e, pair in enumerate(m.pair)}
    velocity = np.zeros(30)
    u = np.zeros_like(z)
    for k in range(len(f) - 1):
        v = u[k] @ c
        velocity += f[k] - 0.48 * c @ (np.sin(v / 3) + np.sin(v / 2))
        u[k + 1] = u[k] + velocity / 3
    return w, f, z, m.port, u, lookup


def path(config, lab, start, skip=False):
    """Local chronological scan. Include every turn before and after each crossing."""
    w, f, z, port, u, lookup = config
    home = start
    rotations = []
    legs = []
    link_phase = 0.0
    for k, order in enumerate(lab):
        j = 0
        rot = np.eye(5, dtype=complex)
        while j < 3:
            other = int(order[home, j])
            pair = tuple(sorted((home, other)))
            e = lookup[pair]
            direction = 1 if home < other else -1
            a, b = (w[k, home, j] // 27, w[k, home, j] // 9 % 3)
            rot = ports.pulse(port[e], direction * z[k, e]) @ rot
            if f[k, e] and not (skip and abs(a - b) == 2):
                legs.append([k + 1, home, other])
                link_phase += direction * u[k, e]
                j = order[other].tolist().index(home)
                home = other
            j += 1
        at = w[k, home]
        read = bool((at // 27 != at // 3 % 3).any() and at[-1] // 3 % 3 == 1)
        if read != (k + 1 == len(w)):
            raise ValueError("wrong read or premature reset")
        rotations.append(rot)
    return np.array(rotations), float(-5 * link_phase / 6), home, legs


def predict(config, lab, ledger, raw_q, prepared_phase=0.0):
    # All factors preserve each block. The two scalar transport phases can be
    # commuted past them and their relative phase applied at the detector.
    results = {}
    for ident in ("D", "V"):
        r = ledger[ident]
        start = r["origin"]
        E, phase, home, legs = path(config, lab, start)
        if r["detector"] != home or legs[-1][-1] != home:
            raise ValueError("receiver")
        nominal = clock.turn(1)
        single = nominal.copy()
        single[3:, 3:] = np.eye(2) * np.exp(-1j * pi / 6)
        choices = np.stack(
            (
                nominal,
                clock.turn(0),
                clock.turn(1 - 1 / GAP),
                clock.turn(1 + 1 / GAP),
                single,
            )
        )
        default = choices[[0, 0, 0, 0, 4]]
        ray = np.tile(reader.RESET, (len(choices), 1))
        if start == 11:
            ray[:, 3:] *= np.exp(1j * prepared_phase)
        for k, rot in enumerate(E, 1):
            spin = choices if 2 <= k <= GAP + 1 else default
            ray = (np.einsum("kij,kj->ki", spin, ray)) @ rot.T

        def prob(y, site, angle):
            obs = -1j if site % 2 else 1
            return float(abs(y[0] + obs * y[3] * np.exp(1j * angle)) ** 2 / 2)

        probs = {
            key: prob(y, home, phase) for key, y in zip(TESTS[:5], ray, strict=True)
        }
        probs["bare"] = prob(ray[0], home, 0.0)
        probs["no_cut"] = prob(ray[0], home, phase - raw_q * r["delta"])
        other = ledger["V" if ident == "D" else "D"]["origin"]
        rotations, offset, endpoint, _ = path(config, lab, other, skip=True)
        if endpoint != home:
            raise ValueError("missing comparison")
        y = reader.RESET.copy()
        if other == 11:
            y[3:] *= np.exp(1j * prepared_phase)
        for rot in rotations:
            y = rot @ nominal @ y
        probs["no_exchange"] = prob(y, home, offset)
        probs["fair"] = 0.5
        results[ident] = dict(home=home, legs=legs, phase=phase, prob=probs)
    return results


def forecast(info, tape, prepared_phase=0.0):
    lab = tape["lab"]
    ledger = phase_math.ledger(info, {"lab": lab}, belt.SIDE)
    data = layout(info, tape)
    q = int(data[1][0] @ belt.W / 6)
    pred = predict(data, lab, ledger, q, prepared_phase)
    return dict(q=q, ledger=ledger, **pred)


def trial(info, tape, signs):
    r = forecast(info, {k: tape[k] for k in ("lab", "lo", "hi")})
    for ident in ("D", "V"):
        row = r[ident]
        observed = int(signs[-1, row["home"]])
        if observed not in (-1, 1):
            raise ValueError("no terminal read")
        row["sign"] = observed
    return r


def likelihood(rows, which=("D", "V")):
    observations = [a[i] for a in rows for i in which]
    y = np.array([x["sign"] > 0 for x in observations])

    def get(key):
        p = np.array([x["prob"][key] for x in observations])
        if not np.all((0 < p) & (p < 1)):
            raise ValueError("degenerate probability")
        return np.stack((1 - p, p))

    null = get("nominal")
    totals = {}
    for k in TESTS[1:]:
        p = get(k)
        ll = np.log(null / p)
        mu = np.sum(null * ll, axis=0)
        var = np.sum(null * (ll - mu) ** 2, axis=0)
        totals[k] = dict(
            gain=float(np.where(y, ll[1], ll[0]).sum()),
            expected=float(mu.sum()),
            sd=float(sqrt(var.sum())),
        )
    return dict(
        count=len(y),
        positive=int(sum(y)),
        expected=float(null[1].sum()),
        comparisons=totals,
    )


def report():
    rows = [dict(key=key, **trial(*arm)) for key, arm in interval_runs.load()]
    return dict(
        receipt=packet.digest(interval_runs.BOOK),
        arms=len(rows),
        joint=likelihood(rows),
        by_hand={h: likelihood(rows, [h]) for h in ("D", "V")},
        by_q={str(q): likelihood([r for r in rows if r["q"] == q]) for q in belt.POL},
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
