"""Reverse the native echo and test whether both waits can be short."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import dominant_rim as rim
from ..row_27 import reciprocity as links, return_time as echo

OUT = Path(__file__).with_suffix(".json")


def opposite(rho, gates, wait):
    """Advance A undisturbed, then 0 launches X and 12 answers a hit with Y."""
    z = gates[0] @ rho @ gates[0].conj().T
    outcomes = []
    for send in [False, True]:
        hit = np.zeros_like(z)
        for x in links.v.settings():
            trial = links.reset(z, 0, x if send else links.v.MIXED)
            for gate in gates[::-1]:
                trial = gate @ trial @ gate.conj().T
            P = links.local(x, 2)
            hit += P @ trial @ P / 12
        for j in range(wait):
            gate = gates[(j + 1) % 2]
            hit = gate @ hit @ gate.conj().T
        columns = np.zeros((4 - wait % 2, 2))
        for y in links.v.settings():
            test = links.local(y, 0)
            for reply, tag in enumerate((links.v.MIXED, y)):
                trial = links.reset(hit, 2, tag)
                for i in range(len(columns)):
                    columns[i, reply] += links.a.mean(trial, test) / 12
                    gate = gates[(3 + wait + i) % 2]
                    trial = gate @ trial @ gate.conj().T
        outcomes.append(columns)
    diff = outcomes[1] - outcomes[0]
    dd = diff[:, 1] - diff[:, 0]
    assert np.max(abs(dd[:-1])) < 1e-13 and dd[-1] > 0.02
    return dict(
        wait=wait,
        launch=1,
        hit_at=3,
        terminal=list(range(3 + wait, 3 + wait + len(dd))),
        hit_and_final_match=np.round(outcomes, 12).tolist(),
        double_difference=dd.round(12).tolist(),
    )


def lower(a, b):
    """Cover h in [a,b]. F is one-way optical length in counts, L its flat value."""
    assert F(".2915") <= a <= b <= F(".315")
    max_L = rim.energy(a, 3, F(".0011")) / F(".7143")
    width = rim.cap(b, 3, F(".0011")) - 1
    excess = F("1.22895") - 1 - 3 * rim.D * rim.C
    if width <= excess or max_L <= 1:
        return None
    # Round the start of the outer step upwards. Its integral is then a lower bound.
    lo, hi = 0, 10000
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if width * (1 - F(mid, 10000) ** 3) > excess:
            lo = mid
        else:
            hi = mid
    radius = F(hi, 10000)
    assert width * (1 - radius**3) <= excess
    gain = F(".93") * (1 + width * (1 - radius))
    return 2 - (3 - gain) * max_L


def constraints():
    floors = [lower(F(j, 10000), F(j + 1, 10000)) for j in range(2915, 3150)]
    margin = min(x for x in floors if x is not None)
    assert margin > F(".042")
    L = F("1.022")
    assert 4 - 3 * L == F(".934")
    assert 2 - (3 - L) == F(".022")
    return dict(
        if_mean_flat_nonflight_at_most_two=dict(
            mean_inbound_overhead_below=0.022,
            mean_direct_asymmetry_above=0.934,
            mean_phase_shift_above_if_rim_maximal=0.021,
        )
    )


def control(L, length, zero):
    """Same bin schedule. Compare free relay epochs to a matched one."""
    # Timestamps in rim ticks up to a <.00002 correction on the changed trial.
    phase = (-0.499 + 1.5 * (length - L)) if zero else 0.0
    leg = length / 2
    inbound = 1 + phase - leg
    outbound = 1 - phase - leg
    arrival = 4 + phase + leg
    assert 0.0001 < inbound < 0.9999 and 0.0001 < outbound < 0.9999
    assert 4.0001 < arrival < 4.9999
    assert arrival - 2 * length < 1.9998
    return dict(
        epoch=phase,
        leg=leg,
        into_relay=inbound,
        out_of_relay=outbound,
        elapsed=arrival,
        extra=arrival - 2 * length,
    )


def read():
    files = [rim.OUT, echo.OUT, links.OUT]
    raw = [p.read_bytes() for p in files]
    old, first, direct = map(json.loads, raw)
    assert old["source"] == first["source"] == direct["source"]
    assert (
        old["if_zero_offset_and_dominant_energy"]["flat_radius_upper_in_ticks"] == 1.022
    )
    gates = links.a.layer_matrices()
    phases = list(echo.c.d.branches(echo.c.d.setup(gates)[0]))
    trials = {}
    for key, weights in [
        ("reference", echo.c.prepare()[1]),
        ("uniform", echo.c.RANKS / 26),
    ]:
        rho = sum(w * b for w, b in zip(weights, phases, strict=True))
        for edge, value in links.neighbours(rho, gates).items():
            assert abs(value - direct["contrasts"][key][edge]) < 1e-12
        reverse = [opposite(rho, gates, i) for i in range(3)]
        for r, f in zip(reverse, first["terminal_by_wait"][key], strict=True):
            assert [i - 1 for i in r["terminal"]] == f["counts"]
            np.testing.assert_allclose(
                r["double_difference"], f["double_difference"], atol=1e-12, rtol=0
            )
        trials[key] = reverse
    controls = {}
    for c in old["controls"]:
        L = c["flat_radius"]
        if c["fraction"] == 1 and (not c["offset"] or L == 1.35):
            zero = c["offset"] == 0
            controls["zero" if zero else "planck"] = dict(
                flat=control(L, L, zero),
                full_endpoints=[control(L, x, zero) for x in c["one_way_interval"]],
            )
    return dict(
        source=old["source"],
        inputs={p.name: sha256(d).hexdigest() for p, d in zip(files, raw, strict=True)},
        reverse=trials,
        conditional=constraints(),
        synthetic=controls,
        measured_flat_nonflight=None,
        measured_epoch=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
