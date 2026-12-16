"""Distinguish a rotating charge placement from a tag carried by the lower."""

import numpy as np
from scipy.sparse import eye, kron

from ..assignment import circuits, turns
from ..survey import dynamics


def frequencies(accepted, score):
    """Include selection failures and both zero scores in the three-outcome law."""
    if not 0 <= accepted <= 1 or abs(score) > .5+1e-12:
        raise ValueError("Check acceptance and contrast")
    positive = accepted*(.5+score)/2
    negative = accepted*(.5-score)/2
    return [float(negative), float(1-accepted/2), float(positive)]


def encode(h):
    """Keep both charge placements, with exchange active and one binary tag on 5."""
    n = h.shape[0]
    hold = dynamics.RATE*np.array([[1., -1.], [-1., 1.]])
    return kron(np.eye(2), h, format="csr")+kron(hold, eye(n), format="csr")


def comparison(data, pair, pulse, repeats):
    # The observer measures both the booking and the charge placement there.
    local = pair.reshape(2, -1, 2).transpose(1, 0, 2)
    p = np.sum(abs(local[:, :, 0])**2, axis=1)
    np.testing.assert_allclose(local.conj().transpose(0, 2, 1) @ local,
                               p[:, None, None]*np.eye(2), atol=1e-14)
    peak = int(np.argmax(p))
    first = np.outer(local[peak, 0].conj(), local[peak, 0])
    spread = float(np.ptp(np.linalg.eigvalsh(first)))

    # Equal coherent sum over the two positions of the charged arm.
    plus = np.vstack((pair, pair))/np.sqrt(2)
    charged = plus.reshape(2, 2, -1, 2)[0, :, peak]
    corrected = charged.conj().T @ charged
    np.testing.assert_allclose(corrected, p[peak]*np.eye(2)/2, atol=1e-14)

    # Prepare opposite sharp outcomes from the mixed doublet using a planar pulse.
    size = np.linalg.norm(pulse, "fro")/np.sqrt(2)
    passed = float(np.sin((2*repeats+1)*np.arcsin(size))**2/2)
    w, vectors = np.linalg.eigh(pulse)
    np.testing.assert_allclose(w, [-size, size], atol=1e-13)
    # The full switch restricted to a selected arm has no dependence on the tag.
    out = local @ vectors
    starts = circuits.orders(circuits.find(data))
    i, j = starts[:, :2].T
    admitted = float((p[i] @ p[j])/4)
    contrasts = []
    for side in (0, 1):
        links = np.sum(out[i, :, 0].conj()*out[j, :, side], axis=1)
        contrasts.append(float((abs(links)**2).sum()/(8*admitted)))
        # Check the heaviest start by direct evolution of the tagged occupations.
        k = int(np.argmax(p[i]*p[j]))
        a, b = i[k], j[k]
        exact = turns.tagged(out[a, :, 0]/np.sqrt(p[a]), out[b, :, side]/np.sqrt(p[b]))
        np.testing.assert_allclose(exact, .5*abs(links[k])**2/(p[a]*p[b]), atol=1e-13)
    np.testing.assert_allclose(sum(contrasts), .5, atol=1e-12)
    accepted = admitted*passed**2
    counts = [frequencies(accepted, score) for score in contrasts]
    return dict(report=int(data.reports[peak]), sharp_spread=spread,
                attached_spread=float(np.ptp(np.linalg.eigvalsh(corrected))),
                repeats=repeats, passed=passed, accepted=accepted, scores=counts,
                matched=contrasts[0], opposed=contrasts[1])
