"""Encode a return only at a receiver hit. Compare replies on the sender's clock."""

from pathlib import Path
import json
import numpy as np

from ..row_26 import patch_charge as c
from ..consensus import volume_response as v

OUT = Path(__file__).with_suffix(".json")


def experiment(pair, gates, wait):
    # X is forward tag, independent Y for the answer. Comparing arms where
    # the answer choice has no effect on a miss cancels every miss exactly.
    out = []
    for signal in (False, True):
        kept = np.zeros((27, 27), dtype=complex)
        for x in v.settings():
            rho = np.kron(pair, x if signal else v.MIXED)
            for gate in gates:
                rho = gate @ rho @ gate.conj().T
            test = np.kron(x, c.a.PAIR)
            kept += test @ rho @ test / 12
        hit = float(kept.trace().real)
        for t in range(wait):
            g = gates[t % 2]
            kept = g @ kept @ g.conj().T
        # Do not renormalize. Both reply choices have denominator all launches.
        after = c.a.pair(kept, 0)
        if wait % 2:
            # B and then A.
            rates = short_return(after, gates)
        else:
            rates = v.detect(after, 0, gates)
        diff = rates[:, 1] - rates[:, 0]
        odd = c.a.mean(after, c.a.ODD)
        np.testing.assert_allclose(diff[:-1], 0, atol=1e-14)
        assert abs(diff[-1] - (hit + 3 * odd) / 12) < 1e-14
        out.append(
            dict(
                hit=hit,
                miss=1 - hit,
                hit_and_odd=odd,
                hit_and_final_match_blank_tag=rates.tolist(),
                response=diff.tolist(),
            )
        )
    dd = np.subtract(out[1]["response"], out[0]["response"])
    return dict(
        wait=wait,
        counts=list(range(2 + wait, 2 + wait + len(dd))),
        forward_blank=out[0],
        forward_tag=out[1],
        double_difference=dd.tolist(),
    )


def short_return(pair, gates):
    # Sender 0 can join B immediately at an odd delay.
    rates = np.zeros((3, 2))
    for y in v.settings():
        test = np.kron(c.a.PAIR, y)
        for i, probe in enumerate([v.MIXED, y]):
            rho = np.kron(probe, pair)
            for lag, g in enumerate([c.a.IDENTITY, gates[1], gates[0]]):
                rho = g @ rho @ g.conj().T
                rates[lag, i] += c.a.mean(rho, test) / 12
    return rates


def run():
    gates = c.a.layer_matrices()
    branches = list(c.d.branches(c.d.setup(gates)[0]))
    _, w = c.prepare()
    rows = {}
    for label, z in [("reference", w), ("uniform", c.RANKS / 26)]:
        rho = sum(t * op for t, op in zip(z, branches, strict=True))
        pair = c.a.pair(rho, 1)
        rows[label] = [experiment(pair, gates, wait) for wait in [0, 1, 2]]
    return dict(
        source=c.a.check_chart(),
        terminal_by_wait=rows,
        clock="12 continuing records from launch",
        proper_radial_echo=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
