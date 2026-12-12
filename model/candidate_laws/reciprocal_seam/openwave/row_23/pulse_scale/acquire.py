"""Simulate the two signed visits directly in the field's Weyl representation."""

import argparse
import json
from pathlib import Path

import numpy as np

from ....electric import repair_terms, swap_term
from ..pair_response import measure as native
from ..price_spectrum.design import HOLD, WAITS

HERE = Path(__file__).resolve().parent
UNIT = 10**12
AGES = sorted(set(HOLD + WAITS))


def acquire(archive):
    f, pairs, meta = native.preparation(
        native.LDC.resolve(), native.MANIFEST if archive else None
    )
    assert pairs[0]["owners"] == (1, 3) and pairs[0]["displacement"] == 3
    r = f.chart.seams.tolist().index([52, 56])
    terms = repair_terms(6, 0)
    assert len(terms) == 4 and sorted(t.flux for t in terms) == [0, 0, 3, 3]
    assert all(4 * t.amplitude**2 == 1 for t in terms)
    out = {}
    for name, k in (("registered", 18), ("mixed", 18), ("changed", 27)):
        trials = []
        for reader, q in ((1, 1), (5, -3)):
            go = swap_term(4, reader)
            undo = swap_term(go.left, go.right, go.flux)
            assert (go.flux, undo.flux, undo.left, undo.right) == (q, 0, 4, reader)
            rho = np.zeros(80)
            rho[[1, 10, 25]] = -3
            rho[56] = q
            rho[[0, 2, 4, 5, 6, 7, 8, 9, 12, 13, 14, 15][: 9 - q]] = 1
            bg = f.Gm @ f.potential(rho)
            kicks = np.column_stack((f.kick(pairs[0]["seam"], 3), f.kick(r, q)))
            grad = f.coulomb(kicks)[0]
            alpha = (
                f.mode_kick(kicks)
                * ((f.Om - 0.5j * f.h * f.w) / f.w / np.sqrt(2 * k * f.Om))[:, None]
            )

            def segment(bit, visit, n):
                x = np.array([bit, visit])
                a = alpha @ x
                static = bg + grad @ x
                rot = np.exp(-1j * f.phi * n)
                angle = n * f.h * (static @ static) / (2 * k) - sum(
                    abs(a) ** 2 * rot.imag
                )
                return np.exp(-1j * angle), (rot - 1) * a

            def fringe(t, visit, z):
                def branch(bit):
                    u, b = segment(bit, visit, 1)
                    v, c = segment(bit, 0, t)
                    R = np.exp(-1j * f.phi * t)
                    y = R * b
                    w = y + c
                    x = R * np.exp(-1j * f.phi) * z
                    return u * v * np.exp(
                        1j * (np.vdot(y, c).imag + np.vdot(x, w).imag)
                    ), x + w

                a, x = branch(1)
                b, y = branch(0)
                return (
                    a.conjugate()
                    * b
                    * np.exp(
                        -(np.linalg.norm(x - y) ** 2) / 2 + 1j * np.vdot(x, y).imag
                    )
                )

            z = np.zeros(len(f.w), complex)
            mixture = [(1, z)]
            if name == "mixed":
                # Two different coherent inputs, with an added fixed phase
                # on the first occupied visit sector for the offset control.
                v = np.exp(1j * np.arange(len(z))) * 0.7
                mixture = [(0.4, v), (0.6, -0.5 * v)]
            records = []
            for t in AGES:
                row = []
                for visit in (0, 1):
                    val = sum(w * fringe(t, visit, z0) for w, z0 in mixture)
                    if name == "mixed":
                        val *= np.exp(1j * 0.37 * visit)
                    assert abs(val) <= 1 + 1e-12
                    row.append(
                        [round((1 + x) * UNIT / 2) for x in (val.real, val.imag)]
                    )
                records.append(row)
            trials.append(dict(q=q, blanks=records))
        out[name] = trials
    return dict(
        release=meta["release"],
        seed=meta["seed"],
        manifest_sha256=meta["manifest_sha256"],
        archive_sha256=meta["archive_sha256"],
        ldc_sha256=meta["ldc_sha256"],
        design_sha256=native.sha(HERE / "DESIGN.md"),
        receiver=[1, 3],
        visitor=[52, 56],
        unit=UNIT,
        ages=AGES,
        banks=out,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    r = acquire(not opt.archive_only)
    path = HERE / "records.json"
    if opt.write:
        with path.open("x") as stream:
            stream.write(json.dumps(r, separators=(",", ":")) + "\n")
    old = json.loads(path.read_text())
    for name in r["banks"]:
        for a, b in zip(r["banks"][name], old["banks"][name], strict=True):
            np.testing.assert_allclose(a.pop("blanks"), b.pop("blanks"), atol=1, rtol=0)
    assert old == r
    print("Verified both quadratures at all 67 waits.")
