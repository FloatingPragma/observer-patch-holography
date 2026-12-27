from itertools import product
from math import isclose

import numpy as np
import pytest

from . import law, settings, trial
from ..janus.split_reader.turn import dot


def test_fourth_moment():
    fourth = np.einsum("ni,nj,nk,nl->ijkl", *([law.V]*4))/12
    moment = np.einsum("ij,kl->ijkl", np.eye(3), np.eye(3))
    np.testing.assert_allclose(fourth, (moment+moment.swapaxes(1,2)+moment.swapaxes(1,3))/15,
                               atol=1e-14)


@pytest.mark.parametrize("hand", trial.HANDS)
def test_all_oblique_settings(hand):
    for i, j in product(law.PORTS, repeat=2):
        if abs(dot(i,j)) == 1:
            continue
        p, v = law.V[[i,j]]
        u = settings.transfer(p,v,hand)
        image = settings.alignment(i,j)
        predictions = []
        for k in law.PORTS:
            change, e, f = settings.prediction(i,j,k,hand)
            # Integrate the hidden signed reply over both verdicts.
            direction = law.V[k]
            average = sum((1+w*(direction@u))*settings.transfer(p,w*direction,hand)/2
                          for w in (-1,1))
            predictions.append(average)
            assert np.linalg.norm(average-change-settings.transfer(p,u,hand)/3) < 1e-13
            q = min(image[k],law.network.opp[image[k]])
            before = np.stack((change,e,f)) @ law.V.T
            after = np.stack(settings.prediction(0,image[j],q,hand)) @ law.V[image].T
            np.testing.assert_allclose(before,after,atol=1e-13)
        np.testing.assert_allclose(np.mean(predictions,axis=0),settings.transfer(p,u,hand)/3,
                                   atol=1e-13)
        score = np.var(predictions,axis=0).sum()/3
        b = .25+(hand*settings.paired.C)**2
        assert isclose(score, (1+2*b)*(1+4*b)/225 + (1+4*b*b)/675)


def test_settings_on_independent_releases():
    for j, (hand,entry) in enumerate(zip(trial.HANDS,settings.records(),strict=True)):
        assert entry["hand"] == hand and entry["first"] == 49900000+2000*j
        assert entry["unused"] + sum(row[-1] for row in entry["rows"]) == 24*1536
        scores = list(settings.measure(entry))
        assert len(scores) == 5 and scores[0][1] > scores[0][3]
        for n, result, predicted, width in scores:
            assert n and abs(result-predicted) < width
        for first, last in zip(scores[1:3],scores[3:],strict=True):
            assert (abs(first[1]-last[1]) > first[3]+last[3]) == bool(hand)
