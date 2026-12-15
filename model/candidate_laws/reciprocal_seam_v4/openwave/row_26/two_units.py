"""Four steady variations on one registered release and two independent entropy units."""

from itertools import combinations
from math import log
from pathlib import Path
import json

import numpy as np
import sympy as sp

from . import nested_screen as n
from . import two_doors as doors

OUT = Path(__file__).with_suffix(".json")
STRENGTH = sp.Rational(1, 6000)
COORDS = ("G_binary", "G_ternary", "B_binary", "B_ternary")


def readings():
    """Rows X,w at each triple. Columns are cosine 1,3 and sine 1,2."""
    re, im = n.powers()
    out = []
    for name in n.REGIONS:
        swaps = [n.swap(x + y) for x, y in combinations(name, 2)]
        # w = (1 - Re average cycle)/2
        cycle = swaps[0] @ swaps[1]
        for effect, scale in [(sum(swaps), 6), (-cycle, 2)]:
            row = []
            for u in (1, 5, 2, 4):
                a = 42 * re[u] - int(re[u].trace()) * n.EYE.astype(object)
                b = 42 * im[u] - int(im[u].trace()) * n.EYE.astype(object)
                x, _ = n.read((a, b), effect)
                row.append(sp.Rational(x, 42**2 * n.DEN * scale))
            out.append(row)
    return sp.Matrix(out)


def coefficients():
    # ln(2) and ln(3) coefficients in the unresolved class entropy
    k = sp.Rational(3, 10)
    m = sp.Matrix([[1, 0], [k, k]])
    return sp.diag(m, m) * readings()


def sectors(dx, dw):
    """Changes of symmetric, mixed and alternating probabilities."""
    dm = sp.Rational(4, 3) * dw
    return sp.Matrix([dx - dm / 2, dm, -dx - dm / 2])


def local_trials():
    u = doors.rc.ordered_gate()
    port = doors.rates(u, 2)
    hits = np.stack([port["return"], port["through"]])
    arms = {}
    for unit, dw, base in (("binary", -1, 2), ("ternary", sp.Rational(10, 3), 3)):
        dp = sectors(int(base == 2), dw) * STRENGTH
        loc = np.array(dp, dtype=float).ravel()
        delta = hits @ loc
        dz = float(STRENGTH) * log(base)
        assert abs(doors.gains(port) @ delta - dz) < 1e-15
        arms[unit] = dict(
            sector_change=list(dp),
            dZ=dz,
            return_and_transmission=(hits @ doors.BLANK + delta).tolist(),
            plus_minus_difference=(2 * delta).tolist(),
        )
    return dict(blank=(hits @ doors.BLANK).tolist(), **arms)


def axes():
    m = coefficients()
    z = m.inv() * STRENGTH
    sizes = [sum(map(abs, z[:, i])) for i in range(4)]
    closing = -z * sp.ones(4, 1)
    assert max(sizes + [sum(map(abs, closing))]) < sp.Rational(1, 16)
    # Each column is a full, admissible launch around the same faithful blank.
    return dict(
        determinant=m.det(),
        drive_for_unit_step=z.tolist(),
        one_norms=list(sizes),
        fifth_drive=list(closing),
        fifth_one_norm=sum(map(abs, closing)),
    )


def survey(outcomes):
    """First four contrasts in a blind uniform five-preparation mixture."""
    y = np.asarray(outcomes, dtype=float)
    if y.shape[0] != 5:
        raise ValueError("One rate per supplied preparation")
    return y[:4] - y.mean(axis=0)


def response(volume):
    """Compensate one measured volume gradient in the two normalized drives."""
    x, y = volume
    norm = abs(x) + abs(y)
    if not norm:
        return np.eye(2)
    return np.array([[y, -x]]) / norm


def mixture():
    port = doors.rates(doors.rc.ordered_gate(), 2)
    hits = np.stack([port["return"], port["through"]])
    arms = axes()
    tangent = readings() * sp.Matrix(arms["drive_for_unit_step"]).row_join(
        sp.Matrix(arms["fifth_drive"])
    )
    ps = [
        doors.BLANK + np.array(sectors(dx, dw), dtype=float).ravel()
        for dx, dw in tangent[:2, :].T.tolist()
    ]
    rates = np.stack([hits @ sector for sector in ps])
    measured = survey(rates)
    assert (
        np.max(abs(measured @ doors.gains(port) - np.log([2, 3, 1, 1]) / 6000)) < 1e-14
    )
    return dict(
        rates=rates.round(14).tolist(),
        contrasts=measured.round(14).tolist(),
        independent_area=None,
        independent_volume=None,
    )


def report():
    homes = json.loads(n.OUT.read_bytes())["holders"]
    return dict(
        release=n.reg.RELEASE,
        manifest_sha256=n.reg.DIGEST,
        holders=homes,
        columns=["cos_1", "cos_3", "sin_1", "sin_2"],
        rows=list(COORDS),
        unit=STRENGTH,
        X_w_per_end=readings().tolist(),
        binary_ternary_per_end=coefficients().tolist(),
        **axes(),
        GHI_through_I_and_V=local_trials(),
        GHI_mixture=mixture(),
        singular_volume_ratio=log(3) / log(2),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), default=str, indent=2) + "\n")
