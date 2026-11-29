import gzip
import json

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_02.ordinary_dispersion.__main__ import (
    DELTA, HERE, N, SPECTRA, acquire, calendar, estimates, law, operators, sphere, summarize,
)


def test_adjacent_contact_and_receiver_effects_for_whole_orbital():
    swap = np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    first = np.kron(law.SECTORS[1], np.eye(6))
    second = swap @ first @ swap
    for edge in law.LABELLING:
        # The sector effects after actual native repairs, summed across signs and outputs.
        effect = np.zeros((36,36),complex)
        for sign in (1,-1):
            for op in law.pair_kraus(law.seam_kraus(edge, np.sqrt(2) if sign < 0 else 0)):
                k = op @ ((np.eye(36)+sign*swap)/2)
                effect += k.conj().T @ first @ k
        np.testing.assert_allclose(effect, (first+second)/2, rtol=0, atol=2e-13)
    mixed_clear = law.SECTORS[0]/3
    odd = (np.eye(36)-swap).reshape(6,6,6,6)/2
    observed = np.einsum("ibjd,db->ij",odd,mixed_clear)
    np.testing.assert_allclose(observed, (2*np.eye(6)+law.SECTORS[1])/6)


def test_replay_reads_all_preparations_and_calendar_response():
    d = acquire()
    assert d == json.loads(gzip.decompress((HERE/"counts.json.gz").read_bytes()))
    summary = summarize(d)
    P, (vals, basis) = operators()
    raw = json.loads(gzip.decompress((sphere.HERE/"formation.json.gz").read_bytes()))
    archived = {(cell["level"],cell["cell"]):cell for region in raw["levels"].values() for cell in region["cells"]}
    for lab in d["stations"]:
        cal = lab["receiver_calibration"]
        slope = (cal["scanned_swap_minus"][1]-cal["scanned_swap_minus"][0])/N
        for c in lab["cells"]:
            level, cell, port = c["source"]
            assert set(c["winding"]) == {"-1","1"}
            for sign, bank in c["winding"].items():
                assert abs((2*bank["draws"][0]/N-1)-int(sign)*np.sin(2*np.pi/5)) < 2*DELTA
            for t in (8,16,32):
                for eigen in SPECTRA:
                    cols = basis[:,np.isclose(vals,eigen)]
                    weights = cols @ cols[port]
                    weights /= max(abs(weights))
                    forecast = weights[port]*(1-eigen/60)**t
                    measured = estimates(c["cell_stops"]["local"][str(t)], cal)
                    for val, error in zip(measured, (DELTA, 2*DELTA/slope),strict=True):
                        assert abs(val @ weights-forecast) < np.linalg.norm(weights,1)*error
            field = np.eye(15)[port]
            tape = sphere.clock.rest.sphere.steps(archived[level,cell])
            for t in (0,30,84):
                prediction = calendar(field,tape[:t])
                a = estimates(c["gateway_stops"]["original"][str(t)],cal)
                b = estimates(c["gateway_stops"]["removed"][str(t)],cal)
                for i,error in enumerate((2*DELTA,4*DELTA/slope)):
                    assert max(abs(a[i]-b[i]-prediction)) < error
                assert abs(prediction.sum()-1) < 1e-13
    assert summary["largest_local_signed_phase"] < 2*DELTA
