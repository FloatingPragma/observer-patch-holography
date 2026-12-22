"""Checks on the direct native branch, using full records and independent single-port means."""
import json
from pathlib import Path

import numpy as np
import pytest
from model.candidate_laws.mamenas_visser import candidate as law

from model.experiments.replay_comparison import check_replay

from .instrument import commissioned, direct_history, pulse_read
from .measure import run
from .review.audit_check import audit


def test_energy_response_from_one_port_reductions():
    basis,_=commissioned()
    H=basis @ np.diag([0,1,2]) @ basis.conj().T
    W=law.seam_kraus((0,1),np.sqrt(2))[0][:3,:3]
    increment=W.conj().T @ H @ W-H
    G=np.outer(basis[:,0],basis[:,0].conj())
    mu=(np.eye(3)-G)/2
    # Conditional on odd exchange, the two reduced populations always sum to
    # the initial occupied distribution plus the cold stock. There are two
    # split contacts each with probability one half of taking the odd branch.
    split_gain=np.trace(increment@(mu+G)).real
    dephased_gain=(15/16)*np.trace(increment@mu).real
    for layout,mix,target in [
        ("joined",False,0),("joined",True,dephased_gain),
        ("split",False,split_gain),("split",True,split_gain)]:
        _,p=pulse_read(basis,layout,mixture=mix)
        assert np.dot(np.arange(9),p)-3==pytest.approx(target,abs=1e-12)


def test_first_hit_and_closed_receiver_are_different_records():
    basis,_=commissioned()
    for name,p in (("sharp",.5),("weak",.25),("fresh_delivery",0.)):
        hits,survival,initial,reuse=direct_history(basis,name)
        np.testing.assert_allclose(initial,[0,p,p],atol=1e-13)
        for t,law_at_t in enumerate(hits):
            assert abs(survival[t]+hits[:t+1].sum()-1)<1e-12
            assert abs(law_at_t[1,2]-.5*p*(1-p)**t)<1e-13
            assert abs(law_at_t[2,1]-.5*p*(1-p)**t)<1e-13
        if p:
            np.testing.assert_allclose(reuse,[0,p],atol=1e-13)
        else:
            assert reuse is None


def test_stored_evidence_and_physical_mutation():
    folder = Path(__file__).parent
    archived = json.loads((folder / "results.json").read_text())
    replayed = run()
    thresholds = json.loads((folder / "THRESHOLDS.json").read_text())

    # A platform-specific multinomial rejection can advance the seed stream.
    # Check both complete draw banks against the independent finite record law.
    for report in (archived, replayed):
        audit(report, thresholds, weakened=False)

    def without_seeded_draws(report):
        protocol = dict(report["sample"])
        del protocol["seeded_draws"]
        return {**report, "sample": protocol}

    check_replay(without_seeded_draws(replayed), without_seeded_draws(archived))
    with pytest.raises(ValueError, match="transfer hazard"):
        run(weaken_aperture=True)
