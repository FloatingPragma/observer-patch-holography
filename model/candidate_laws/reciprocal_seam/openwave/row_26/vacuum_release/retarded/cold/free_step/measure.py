"""Extra c2/c4 comparison of a tag stopped at the original cold release."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold import (
    measure as c,
)

HERE = Path(__file__).resolve().parent
RESULT = HERE / "readings.json"


def isolated(E, grid, charge):
    """Isolated phase before minus after the hop; site-independent terms cancel."""
    fixed = [c.V[i] + 24 * c.U[i] for i in (0, 2, 4)]
    companions = (1, 1, 1) if charge == -3 else (-3, 1, 1)
    coords = 3 * grid[:, None, :] + c.V
    price = (
        np.array(
            [
                [
                    sum(
                        q * c.potential(E, site, y)
                        for y, q in zip(fixed, companions, strict=True)
                    )
                    for site in row
                ]
                for row in coords
            ]
        )
        * charge
        / 54
    )
    return np.roll(price, 1, axis=1) - price


def velocity(work, w, kick, derivative, extra):
    """Blank and high-minus-low source derivatives of the endpoint current."""
    a, b = work
    phase = np.exp(1j * ((kick @ c.D1.T)[:, None, :] + extra))
    response = (b + 1j * (derivative @ c.D1.T)[:, None, :] * a) * phase
    blank = a * phase
    v = np.einsum("wfe,wfe,ei->wi", w, response.imag, c.D1)
    # Signed work counts at opposite terminal phase kicks read the same current.
    for axis in c.AXES:
        z = np.exp(1j * np.pi * (c.D1 @ axis))
        plus = -np.sum(w * (response * z).real, axis=(1, 2))
        minus = -np.sum(w * (response * z.conj()).real, axis=(1, 2))
        np.testing.assert_allclose(v @ axis, (plus - minus) / 4, atol=1e-15, rtol=0)
    return np.einsum("wfe,wfe,ei->wi", w, blank.imag, c.D1), v


def data():
    original = (c.HERE / "readings.json").read_bytes()
    rows = json.loads(original)["rows"]
    index = {(z["R"], z["mesh"], z["charge"], z["T"], z["width"]): z for z in rows}
    grid, _, w, _ = c.prepare()
    E, _, coarse, fine = c.grids(1024)
    out = []
    for R in c.RANGES:
        for mesh, G in enumerate((coarse, fine)):
            F, _, (D, Y) = c.propagate(G, grid + R * c.U[0], 393, single=True)
            for q in (-3, 1):
                delta = isolated(E, grid, q)
                for T in (334, 392):

                    def pair(t):
                        return c.read(E, grid, R, q, F, D, Y, T + t, True)

                    before = pair(0)
                    k, dk, *_ = c.stop(before, w)
                    blank, v = velocity(before, w, k, dk, 0)
                    np.testing.assert_allclose([blank, v], 0, atol=2e-14, rtol=0)
                    after = pair(1)
                    drift, ahead = velocity(after, w, k, dk, delta)
                    _, retuned = velocity(after, w, k, dk, 0)
                    _, earlier = velocity(pair(-1), w, k, dk, -delta)
                    for i, width in enumerate(c.WIDTHS):
                        base = index[R, mesh, q, T, width]
                        np.testing.assert_allclose(
                            [k[i], dk[i]],
                            [base["kick"], base["dk"]],
                            atol=2e-13,
                            rtol=1e-8,
                        )
                        step = v[i] - ahead[i]
                        out.append(
                            dict(
                                R=R,
                                mesh=mesh,
                                charge=q,
                                T=T,
                                width=width,
                                parked_inward=base["inward"],
                                blank_drift=drift[i].tolist(),
                                inward_step=step[0],
                                transverse_step=-step[1],
                                inward_centered=(earlier[i, 0] - ahead[i, 0]) / 2,
                                inward_retuned=v[i, 0] - retuned[i, 0],
                            )
                        )
    return dict(cold_sha256=sha256(original).hexdigest(), rows=out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = data()
    if parser.parse_args().verify:
        saved = json.loads(RESULT.read_bytes())
        if saved["cold_sha256"] != result["cold_sha256"]:
            raise ValueError("Input cold receipt changed")
        c.check(result["rows"], saved["rows"])
        print("Verified both free-step windows, charges and regulators.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
