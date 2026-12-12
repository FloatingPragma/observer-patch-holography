"""A local charge pointer before and after the unbooked wait of one A–H birth."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import runpy

import sympy as sp

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ..light_balance.support.fringe import measure as fringe
from ..light_balance.support.medium import measure as medium

OUT = Path(__file__).with_name("readings.json")
E17 = "73aff93e8e72a1a28f3b4535d3d333341e3da02fa76bd6edcd0c950e9ca4ff22"
A, H = medium.A, medium.H


def shift(stock):
    """E17 neutral-pointer shift. The row is the reported three-bit residue."""
    q = CHARGE_THIRDS[stock]
    return sp.eye(8)[:, [(j + q) % 8 for j in range(8)]]


def meter(left, right, *, exchange=False):
    """Use the same shift twice with opposite signs. No controlled wait."""
    other = left
    if exchange:
        step = swap_term(left, right)
        back = swap_term(step.left, step.right, step.flux)
        assert (back.left, back.right, back.flux) == (left, right, 0)
        other = step.left
    op = shift(other).T * shift(left)
    # Fourier settings 0 and 2. Verify coherence before using either outcome.
    u = sp.ones(8, 1) / sp.sqrt(8)
    v = sp.Matrix([(-sp.I) ** j for j in range(8)]) / sp.sqrt(8)
    assert u.dot(v) == 0 and op * u == u
    phase = (v.H * op * v)[0].expand()
    assert op * v == phase * v
    state = op * (u + v) / sp.sqrt(2)
    rates = []
    for basis in (u + v, u + sp.I * v):
        amp = (basis.H * state)[0].expand() / sp.sqrt(2)
        rates.append(sp.simplify(amp * sp.conjugate(amp)))
    return phase, rates


def run(collider=None):
    raw = medium.OUT.read_bytes()
    src = json.loads(raw)
    native = src["native"]
    if collider is not None:
        assert (
            medium.acquire(collider, json.loads(medium.reference.OUT.read_bytes()))
            == native
        )
        e17 = collider / "docs/data/evidence/checks/strict_pair_protocol_check.py"
        assert sha256(e17.read_bytes()).hexdigest() == E17
        protocol = runpy.run_path(str(e17))
        assert protocol["STOCK_CHARGES"] == CHARGE_THIRDS
        protocol["charge_pointer_checks"]()
    contact = next(
        x for x in native["contacts"] if x["peer"][0] == H and x["source"][0] == A
    )
    assert (contact["rank"], contact["guard"], contact["transfer"]) == (4, 1, 0)
    aperture = json.loads(medium.reference.OUT.read_bytes())
    preds = json.loads(fringe.OUT.read_bytes())
    assert (
        src["receipts_sha256"]
        == preds["receipts_sha256"]
        == sha256(medium.reference.OUT.read_bytes()).hexdigest()
    )
    assert preds["lead"] == src["lead"]
    # Independent of the free field, each post-birth local column is quiet.
    checks = 0
    for single in (4, 5):
        for peer in range(7):
            for x, y in ((single, peer), (peer, single)):
                (t,) = repair_terms(x, y)
                assert (t.left, t.right, t.amplitude, t.flux) == (x, y, 1, 0)
                checks += 1
    terms = [r["term"] for r in native["opening"]]
    assert len(terms) == 4
    columns = [
        [
            t[k]
            for k in (
                "left",
                "right",
                "changeThirds",
                "coin",
                "collar",
                "amplitudeHalves",
            )
        ]
        for t in terms
    ]
    columns.sort()
    # The oscillator and signed c1 projection run independently of the pointer.
    m, e, kick = fringe.prepare(aperture["charts"][0], H, False)
    rates = fringe.simulate(m, e, kick, columns)
    assert rates == preds["cases"]["H"]["rates"]
    cases = []
    for exchange in (False, True):
        phases, pointer = {}, {}
        for left, right, d, coin, collar, twice in columns:
            assert abs(twice) == 1
            phase, pair = meter(left, right, exchange=exchange)
            assert phases.setdefault(d, phase) == phase
            pointer[str(d)] = list(map(str, pair))
        relative = (phases[3] / phases[0]).expand()
        c1 = []
        for x, y in rates:
            z = complex(2 * x - 1, 2 * y - 1)
            c1.append(round((1 + (complex(relative) * z).real) / 2, 14))
        cases.append(
            dict(
                exchange_pair=exchange,
                pointer_XY_by_opening_thirds=pointer,
                moved_over_held_phase=str(relative),
                c1_return=c1,
            )
        )
    return dict(
        **{k: src[k] for k in ("release", "run", "manifest_sha256", "lead")},
        medium_sha256=sha256(raw).hexdigest(),
        fringe_sha256=sha256(fringe.OUT.read_bytes()).hexdigest(),
        E17_sha256=E17,
        contact=contact,
        quiet_column_checks=checks,
        scope="Simulated coherent neutral pointer on matched copies. Swaps parked around second read in control.",
        pointer_0th_and_2nd_fourier_settings=True,
        waits=[1, 2, 3],
        cases=cases,
        rest_energy=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    data = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == data
    else:
        OUT.write_text(data)
