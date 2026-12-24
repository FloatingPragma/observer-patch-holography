"""Check the chain by passing path lengths from meeting to meeting."""

import numpy as np

from ..contact_echo import routes
from . import order


def propagate(circuit, panel, a, b, weight):
    # Reconstruct the two markers using the homes alone. A label indexes
    # a local report. Unrelated paths never exchange lengths.
    labels = {(7, 6): 'A', (78, 66): 'B'}
    current = [(-1., ())]*circuit.n
    saved = current.copy()
    cursor = 0
    for t, fired in enumerate(panel.mask):
        for low, high in circuit.order:
            letter = labels.get((high, low))
            event = f'{letter}{t}' if letter else ''
            state = max(current[low], current[high])
            if event == a:
                state = (0., ())
            if event == b:
                return state
            current[low] = current[high] = state
        for home in np.flatnonzero(fired):
            origin = panel.origins[cursor]
            value, ids = saved[origin]
            if value >= 0.:
                alt = (float(value+weight[cursor]), ids+(cursor,))
                current[home] = max(current[home], alt)
            cursor += 1
        for home in np.flatnonzero(fired):
            saved[home] = current[home]
    raise ValueError('missing endpoint')


def verify(info, panel, design):
    circuit = routes.Circuit(info)
    for j, arm in enumerate(order.ARMS, 1):
        p = panel.probability
        weight = abs(order.angle(p[:, j])-order.angle(p[:, 0]))
        for a, b in order.PAIRS:
            value, ids = propagate(circuit, panel, a, b, weight)
            item = design[a+'-'+b][arm]
            if value != item['predicted'] or list(ids) != item['ids']:
                raise ValueError('different clock chain')
