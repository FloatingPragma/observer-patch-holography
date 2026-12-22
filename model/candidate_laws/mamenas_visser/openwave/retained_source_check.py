"""Check each packaged reduction against the native six-level law and carrier inputs."""
import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier

HERE = Path(__file__).resolve().parent
FOLDERS = {17:"row_17/complete_release",22:"row_22/free_interior",31:"row_31/material_reference"}


def source(row):
    inputs = json.loads((HERE/FOLDERS[row]/"INPUT.json").read_text())
    boards = [carrier.cell(), *(carrier.federation(k) for k in range(3))]
    if row == 22:
        assert sorted(map(tuple,inputs["internal"])) == sorted(carrier.CELL_SEAMS)
        for board in boards:
            assert list(map(tuple,inputs["external"][str(board.cells)])) == board.external
        for vector, sign in [(np.eye(3),0),(np.roll(np.eye(3),1,axis=0),0.5)]:
            assert np.isclose((1-np.vdot(vector,vector.T)/3)/2,sign)
        return
    from .row_30.retained_cycle.__main__ import cycle
    routes = inputs.get("cycles",inputs)
    assert list(cycle()) == routes["cell"]
    for board in boards:
        for k in range(board.cells):
            route = [12*k+p for p in routes["cell"]]
            assert all(b in board.neighbours[a] for a,b in zip(route,route[1:]+route[:1]))
    if row == 17:
        from .row_17.__main__ import federation_cycle
        assert federation_cycle() == routes["20_cells"]
        assert np.allclose(law.port_vectors()[0][routes["cell"][1:3]],inputs["first_contact_vectors"])
        from .row_17.verify import site_form, restrict
        import sympy as sp
        x = sp.Symbol("x")
        factors = [x-1,x-sp.Rational(3,4),x**3-13*x**2/16+x/8-sp.Rational(1,1024),
                   x**2-5*x/8+sp.Rational(13,256)]
        # On each winding the largest root is shared by the three- and four-mark forms.
        for marks in (3,4):
            form = site_form(12,marks)
            for k, factor in enumerate(factors):
                poly = sp.Poly(restrict(*form,k).charpoly(x).as_expr(),x)
                ((lo,hi),_) = poly.intervals(eps=sp.Rational(1,10**13))[-1]
                f = sp.Poly(factor,x)
                assert poly.rem(f).is_zero and (f.eval(lo)==0 or f.count_roots(lo,hi)==1)
    s = np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    ident = np.eye(36)
    parity = [(ident+s)/2,(ident-s)/2]
    occ = np.kron(law.SECTORS[1],law.SECTORS[0])
    enroll = np.kron(law.SECTORS[0],law.SECTORS[0])
    for a,b in zip(routes["cell"],routes["cell"][1:]+routes["cell"][:1]):
        for aa,bb in product((-1,1),repeat=2):
            effect = np.zeros((36,36),complex)
            for ab,proj in zip((1,-1),parity):
                contrast = np.sqrt(np.clip(aa+bb-2*ab,0,2))
                ops = law.seam_kraus((a,b),contrast)
                turn = np.kron(sum(ops),sum(ops))
                for two in law.pair_kraus(ops):
                    f = two @ proj
                    effect += f.conj().T @ occ @ f
                assert np.allclose(turn.conj().T @ np.kron(ops[0],ops[0]) @ proj @ enroll,proj @ enroll,atol=1e-13)
                assert np.allclose(turn @ proj,proj @ turn,atol=1e-13)
            assert np.allclose(effect,(occ+s@occ@s)/2,atol=1e-13)
    if row == 17:
        p = routes["cell"]
        turn = law.seam_kraus((p[1],p[2]),2**0.5)[0]
        value = (1-(7/48)**2)*(2-abs(turn[1,1])**2-abs(turn[2,2])**2)/12
        record = json.loads((HERE/FOLDERS[row]/"RECEIPT.json").read_text())
        assert abs(value-record["raw_colour_census_change_first_contact"]) < 1e-12


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("row",type=int,choices=FOLDERS)
    row = parser.parse_args().row
    source(row)
    print(f"OW-{row} source and carrier checks passed.")
