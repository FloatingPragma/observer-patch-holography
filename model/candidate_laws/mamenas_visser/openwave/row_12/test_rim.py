"""Five-copy permutation, rim coverage, and mechanical independence controls."""
import json
from pathlib import Path

import numpy as np

from .__main__ import cell_geometry, path_amplitudes, rim


def test_literal_permutation_on_five_independent_qutrits():
    rng = np.random.default_rng(821)
    factors = []
    for _ in range(5):
        v = rng.normal(size=3) + 1j*rng.normal(size=3)
        v /= np.linalg.norm(v)
        factors.append(np.outer(v,v.conj()))
    full = np.ones((1,1))
    for p in factors:
        full = np.kron(full,p)
    index = np.arange(243).reshape((3,)*5)
    cycled = np.transpose(index,(4,0,1,2,3)).ravel()
    direct = full[np.arange(243), cycled].sum()
    np.testing.assert_allclose(path_amplitudes(factors)["loop"],direct,atol=1e-14)


def test_every_rim_is_the_entire_oriented_vertex_link():
    _, faces = cell_geometry()
    for c in range(12):
        r = rim(c,faces)
        assert c not in r and len(r) == len(set(r)) == 5
        for i,a in enumerate(r):
            assert any({c,a,r[(i+1)%5]}==set(f) for f in faces)


def test_mechanical_and_interferometer_interventions():
    result = json.loads(Path(__file__).with_name("results.json").read_bytes())
    for lab in result["labs"]:
        for record in lab["records"]:
            for panel in record["stops"].values():
                for arms in panel.values():
                    for bit,arm in arms.items():
                        target = int(bit)-1/3
                        for reading in ("momentum","work_odd"):
                            _,lo,hi = arm["charge_units"][reading]
                            assert lo <= target <= hi
                    for quadrature in ("real","imag"):
                        first,second = [arms[q]["phase_readers"]["loop"][quadrature]["interval"] for q in ("0","1")]
                        assert max(first[0],second[0]) <= min(first[1],second[1])
                for bit in ("0","1"):
                    assert panel["uniform"][bit]["phase_readers"]["loop"]["real"]["interval"][0] > .99
                    assert panel["positive"][bit]["phase_readers"]["loop"]["real"]["interval"][1] < -.05
            initial = record["stops"]["0"]["uniform"]["0"]["phase_readers"]
            assert initial["open"]["imag"]["interval"][0] <= 0 <= initial["open"]["imag"]["interval"][1]
            assert initial["open_shifted"]["imag"]["interval"][0] > .85
