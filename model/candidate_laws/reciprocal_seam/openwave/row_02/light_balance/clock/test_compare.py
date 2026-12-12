"""Checks without the archive or a Collider installation."""

from hashlib import sha256
import json
import math

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.clock import compare as c

RESULT = json.loads((c.HERE / "clock.json").read_text())
SOURCE = (c.light.HERE / "light.json").read_bytes()


def test_receipt_and_controls():
    assert RESULT["light_sha256"] == sha256(SOURCE).hexdigest()
    data = json.loads(SOURCE)
    for key, value in c.compare(data["aperture"]).items():
        assert RESULT[key] == value
    assert RESULT["change_in_difference"] > .125
    assert abs(RESULT["common_fringe"]["radians"] - 1/84) < 1e-12
    assert abs(RESULT["turn_at_B"]["radians"] - 1/84 - math.pi/6) < 1e-12
    lo, _, hi = RESULT["coherent"]
    assert lo["B_minus_A"] > .017 and hi["B_minus_A"] == 0


def test_native_words_by_identity():
    # Follow identities, including the colours that carry the same charge.
    data = json.loads(SOURCE)["aperture"]
    charges = {int(i)-c.ORIGIN: q for i, q in data["charges"].items()}
    for j, loop in enumerate(RESULT["loops"]):
        ring = loop["ring"]
        assert set(ring) == {i-c.ORIGIN for i in data["faces"][j]}
        edges = list(zip(ring, ring[1:]+ring[:1], strict=True))
        for parked in (0, 1):
            stock = {i: i for i in charges}
            if j:
                stock[664], stock[667] = stock[667], stock[664]
            initial = stock.copy()
            order = [(loop["inner"], loop["outer"])] * parked
            start = loop["stage"] + order
            current = {}
            for x, y in start + edges + edges[-2:0:-1] + start[::-1]:
                transfer = charges[stock[y]] - charges[stock[x]]
                current[x, y] = current.get((x, y), 0) + transfer
                current[y, x] = current.get((y, x), 0) - transfer
                stock[x], stock[y] = stock[y], stock[x]
            assert initial == stock
            assert [current[e] for e in edges] == [4*(1-parked)]*6
            assert sum(q*q for q in current.values()) == 192*(1-parked)


def test_oscillator_hand():
    # Matrix elements of the three magnetic translations in the number basis.
    axis = np.array([[1, 1, 1], [0, 1, -1], [2, -1, -1]]) / np.sqrt([[3], [2], [6]])
    lam = np.array([4.,7.,7.])
    a = np.diag(np.sqrt(np.arange(1, 18)), 1)
    for f, side in enumerate(("late_A", "early_B")):
        coeff = 4 * axis[:, f] * np.sqrt(lam / (36*np.sqrt(lam-lam**2/36)))
        factors = [expm(1j*r*(a+a.T)) for r in coeff]
        for record in RESULT["readings"] + RESULT["coherent"]:
            t = record.get("displacement", 0)
            p = record.get("occupation", 0)
            u = [-2*t, 1+t][f]
            signal = np.exp(1j*4*u/18)*factors[0][0,0]*factors[1][0,0]
            signal *= (1-p)*factors[2][0,0] + p*factors[2][1,1]
            m = complex(math.cos(1/3), math.sin(1/3)*signal.real)
            assert abs(record[side]["radians"] - np.angle(m)) < 1e-12


def test_no_transfer_to_spectator():
    # In the degenerate plane, rotate a basis that does not use the route.
    eigen = np.array([[1,-1,0], [1,1,-2]], dtype=float) / np.sqrt([[2],[6]])
    p = eigen @ [0,3,-3]
    d = eigen @ [2,-1,-1]
    assert abs(p @ d) < 1e-14
    size = 9
    lower = np.diag(np.sqrt(np.arange(1, size)), 1)
    z = math.sqrt((18/7) / (36*c.light.OMEGA[1]))
    kick = expm(z*(lower.T-lower))
    # A common rotation on an arbitrary spectator amplitudes factors out.
    rotation = np.exp(-1j*c.light.THETA[1]*np.arange(size))
    for v in (np.eye(size)[0], np.eye(size)[1], np.arange(size)/math.sqrt(204)):
        early = np.outer(rotation*kick[:,0], rotation*v) * np.exp(-1j/84)
        late = np.outer(kick[:,0], rotation*v)
        for name, shift in (("in_phase",1), ("quadrature",1j)):
            rate = np.linalg.norm((shift*early[0]+late[0])/2)**2
            assert abs(RESULT["common_fringe"][name]-rate) < 1e-12
