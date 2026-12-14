"""Read 291 once at its wait. Compare tag transfer and central energy."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import three_gains as g

OUT = Path(__file__).with_suffix(".json")
UNIT = g.f.UNIT
PACK = g.PACK


def fractions(a):
    same = 8 * (1 - 1 / a**2)
    psi = 2 * same + 4 * (a - 1)
    return same, psi, 1 - same - psi


def record(rho, mode="four"):
    """Rate after marginalizing over the outcome. Keep all trials."""
    z = rho.reshape(3, 81, 3, 81)
    out = np.zeros_like(z, complex)
    projectors = list(g.f.v.settings())
    if mode == "one":
        projectors = projectors[:3]
    for p in projectors:
        conditional = np.einsum("ba,aibj->ij", p, z)
        reported = np.eye(3) / 3 if mode == "blank" else p
        out += np.einsum("ab,ij->aibj", reported, conditional)
    return out.reshape(243, 243) * (3 / len(projectors))


def reverse(after, layers):
    # Reflect the B-first release and restore the physical path ordering.
    return g.f.probes(after[np.ix_(g.s.R, g.s.R)], layers, ages=1)[0, ::-1]


def repeats(rho):
    meter = g.f.st.src.repeat_effect(False)
    return np.array(
        [np.vdot(meter, g.f.st.src.o.region(rho, j, 2)).real for j in (0, 2)]
    )


def trial(rho, layers):
    a, b = layers
    launched = a @ rho @ a.conj().T
    marked = record(launched)
    # At the first forward stop 291 waits and is never the receiver.
    table = np.array([g.f.probes(rho, layers, ages=1)[0], reverse(marked, layers)])
    fwd, rev = 6 * (table[:, :, 1] - table[:, :, 0])
    area, volume = 1 / fwd[:2].prod(), 1 / rev.prod()
    area_slope = 2 - fwd[:2].sum()
    volume_slope = 3 - rev.sum()
    before, later = repeats(rho), repeats(b @ marked @ b.conj().T)
    e = -4 * ((before - 2 / 3) @ [1, 2])
    return dict(
        blank_tag=PACK(table),
        gains=PACK([fwd, rev]),
        repeat=PACK([before, later]),
        area=PACK(area),
        volume=PACK(volume),
        shape_slope=PACK(2 * volume_slope / 3 - area_slope),
        energy=PACK(e),
        next_odd_change=PACK(-4 * (later - before)),
    )


def read():
    arms, layers = g.prepare()
    controls, _ = g.s.t.sb.trials()
    sources = {k: arms[k] for k in ("reference", "high", "coherent", "erased")}
    sources.update({k: controls[k] for k in ("X", "Y")})
    u, t, r = map(float, fractions(Fraction(101, 100)))
    sources["fixed"] = u * arms["same"] + t * arms["coherent"] + r * arms["reference"]
    rows = {k: trial(state, layers) for k, state in sources.items()}
    first = layers[0]
    checks = {}
    for name in ("high", "X", "coherent"):
        after = first @ sources[name] @ first.conj().T
        settings = [after, record(after, "blank"), record(after, "one"), record(after)]
        checks[name] = PACK([6 * np.diff(reverse(x, layers)[0])[0] for x in settings])
    frames = list(g.frames())
    base = [g.contact(sources["reference"], x) for x in frames]
    for k, rho in sources.items():
        tables = [g.contact(rho, x) for x in frames]
        rows[k]["entropy_delta"] = PACK(
            np.mean(
                [
                    g.c.entropy(t) - g.c.entropy(b)
                    for t, b in zip(tables, base, strict=True)
                ]
            )
        )
        rows[k]["entropy_linear"] = PACK(
            -np.sum((np.array(tables) - base) * np.log(base)) / 4
        )
    return dict(
        chart=json.loads(g.OUT.read_bytes())["chart"],
        inputs={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (g.OUT, g.s.OUT, g.c.WITNESS)
        },
        unit=UNIT,
        trials=rows,
        controls=["unmarked", "discard_to_blank", "one_basis", "four_bases"],
        radial=checks,
        proper_area=None,
        proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
