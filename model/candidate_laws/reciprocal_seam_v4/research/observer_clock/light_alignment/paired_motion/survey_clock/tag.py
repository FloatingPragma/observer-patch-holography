"""Check which stock carries the odd angular response by parking the markers."""

import numpy as np

from ..assignment import circuits, pulse, records, turns
from ..current import planes, response
from ..survey import dynamics


REPEATS = 2**17-1


def native(data, field):
    """Compare the first one-arm moves with a two-contact v4 control."""
    net, slots = circuits.patch(data)
    i, j = data.edges.T
    controls = []
    for side, stock in enumerate((5, 4)):
        eligible = np.flatnonzero((data.count == 1) & (slots[i, side] != slots[j, side]))
        e = eligible[0]
        a, b = slots[data.edges[e], side]
        mid = circuits.relay(net, a, b)
        law = dynamics.Sector([(a, mid), (mid, b)], {a: stock, mid: 0, b: 0}, [0, 0])
        last = law.words.index(tuple(stock if t == b else 0 for t in law.owners))
        signs = list(law.fluxes[last])
        weights = field.weights[eligible]
        np.testing.assert_array_less(0., field.dipoles[eligible])
        if max(weights*field.dipoles[eligible]) > field.cost+1e-10:
            raise ValueError("Check dipoles against trial path")
        controls.append(dict(stock=stock, moves=len(eligible), reports=data.reports[[i[e], j[e]]],
                             terminals=data.labels[data.terminals[[i[e], j[e]]]],
                             writes=signs, v4=float(law.electric[last]), paired=field.dipoles[e],
                             minimum=float(min(field.dipoles[eligible]))))
    return controls


def angular(model, data, pair, amplitude=1/256):
    p = abs(pair[:, 0].reshape(2, -1))**2
    phases = planes.phases(data, p.sum(axis=0) @ data.optics)
    odd = []
    for field in phases.T:
        # Difference of the two reflected input blocks, divided by two.
        a, b = [model.operator(x*amplitude*field) for x in (1, -1)]
        odd.append(pair.conj().T @ ((b-a) @ pair))
    axes = np.array([response.axis(row) for row in odd])
    result = response.orders(odd, REPEATS)
    result["rank"] = np.linalg.svd(axes, compute_uv=False).tolist()
    return odd[1], result


def exchange(data, pair, signal, protocol):
    """Move the lowers only. A spare neutral stays at each unused destination."""
    net, slots = circuits.patch(data)
    if protocol == pulse.THREE:
        starts = circuits.orders(circuits.triangles(data, net, slots))
    elif protocol == pulse.FOUR:
        starts = circuits.orders(circuits.find(data))
    else:
        raise ValueError("Two charges required")
    i, j = starts[:, :2].T
    local = pair.reshape(2, -1, 2).transpose(1, 0, 2)
    p = np.sum(abs(local[:, :, 0])**2, axis=1)
    np.testing.assert_allclose(local.conj().transpose(0, 2, 1) @ local,
                               p[:, None, None]*np.eye(2), rtol=0, atol=1e-14)
    s = np.linalg.norm(signal, "fro")/np.sqrt(2)
    values, vectors = np.linalg.eigh(signal)
    np.testing.assert_allclose(values, [-s, s], rtol=0, atol=1e-13)
    # Opposite scalar reference signs select the two columns at cost s^2/2 each.
    tags = local @ vectors
    accepted = float(p[i] @ p[j])
    peak = int(np.argmax(p[i]*p[j]))
    ends = slots[starts[peak], 0]
    if protocol == pulse.THREE:
        np.testing.assert_allclose(records.replay(net, ends, protocol), [0., 1., 0.],
                                   rtol=0, atol=1e-13)
    else:
        one, a = circuits.trace(net, ends, False)
        two, b = circuits.trace(net, ends, True)
        if a != b or one[:2] != two[:2] or (one[2]-two[2]) % 4 != 2:
            raise ValueError("Exchange word")
    scores = []
    for side in (0, 1):
        links = np.sum(tags[i, :, 0].conj()*tags[j, :, side], axis=1)
        scores.append(float(np.sum(abs(links)**2)/accepted))
        a, b = i[peak], j[peak]
        weight = 2 if protocol == pulse.FOUR else 1
        exact = weight*turns.tagged(tags[a, :, 0]/np.sqrt(p[a]), tags[b, :, side]/np.sqrt(p[b]),
                                    protocol)
        np.testing.assert_allclose(exact, abs(links[peak])**2/(p[a]*p[b]), rtol=0, atol=1e-13)
    np.testing.assert_allclose(sum(scores), 1., rtol=0, atol=1e-12)
    # If the tags stay on the neutral markers every history has identical tag output.
    fixed = weight*float(pulse.contrast(protocol, pulse.evolve(protocol, -1)[0]))
    bypass = weight*float(pulse.contrast(protocol, pulse.evolve(protocol, 1)[0]))
    # A powered amplification with a reflection about the prepared doublet.
    b = np.sin((2*REPEATS+1)*np.arcsin(s))
    return dict(starts=len(starts), peak=data.reports[starts[peak]], scores=scores,
                fixed=fixed, bypass=bypass, admitted=accepted, selected=float(accepted*s**4/4),
                amplified=float(accepted*b**4/4), weight=weight)
