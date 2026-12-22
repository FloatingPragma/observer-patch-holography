"""Neutral preparation, both endpoint sectors, and daughter address on the received stock."""
import argparse
import json

import numpy as np

from .measure import (HERE, I, N, SIGNS, SWAP, actual_source, bank, carry,
                      contact, family, law, limits, prepare, references)


def receiver(incoming, middle, cut=False):
    # Keep the family address coherent through the handoff. Sum the unread
    # outgoing orbital only after the first native instrument has acted.
    x = np.kron(incoming, I[:, middle])
    out = np.zeros((2, 2, 2, 3))
    for i, sign in enumerate(SIGNS):
        branch = (x + sign * SWAP @ x) / 2
        if cut:
            branch = x if i == 0 else 0*x
        ops = law.pair_kraus(law.seam_kraus((1, 5), np.sqrt(2) if i else 0))
        for op in ops:
            amp = (op @ branch).reshape(6, 6)
            np.testing.assert_allclose(amp[:, 3:], 0, atol=1e-12)
            for j, release in enumerate(SIGNS):
                for moved in (0, 1):
                    m = carry((5, 11), release, bool(moved))
                    at_stock = amp[:, :3] @ m.T
                    out[i, j, moved] += (abs(at_stock)**2).sum(axis=0)
    return out


def run():
    _, stocks, order, _ = family.sources()
    terminal, middle, _ = order
    modes = references()[0][0][0]
    source = []
    joint = []
    standards = []
    for arm, index in [('emitted', 2), ('host', 1)]:
        _, _, density, outcomes = actual_source(arm)
        v = modes[:, index]
        np.testing.assert_allclose(density, np.outer(v, v.conj()), atol=1e-12)
        source.append(outcomes)
        standard = contact((1, 5), v, middle, modes).sum(axis=(0, 1))[:3]
        standards.append(standard)
        table = receiver(v, middle)
        for moved in (0, 1):
            np.testing.assert_allclose(table[:, :, moved].sum(axis=(0, 1)),
                                       standard / 2, atol=1e-12)
        cut = receiver(v, middle, cut=True)
        np.testing.assert_allclose(cut[:, :, 1].sum(axis=(0, 1)),
                                   np.eye(3)[middle]/2, atol=1e-12)
        joint.append(table)
    delivery = []
    for edge in ((5, 9), (0, 5)):
        delivery.append([[np.linalg.norm(carry(edge, sign, bool(m)))**2/3
                          for m in (0, 1)] for sign in SIGNS])
    handoff = np.einsum('ab,cd->abcd', *delivery)
    stations = []
    for seed in (241171, 241177):
        rng = np.random.default_rng(seed)
        calibration = [bank(rng, p, N) for p in standards]
        rows = []
        for upper_weight in (.25, .75):
            prediction = [sum(w * limits(int(c[k]), N) for w, c in
                              zip((upper_weight, 1-upper_weight), calibration))
                          for k in range(3)]
            prep = prepare(rng, stocks['independent_charts'][2], middle, handoff)
            arms = bank(rng, [upper_weight, 1-upper_weight], prep['ready'])
            records = []
            for a, (starts, target) in enumerate(zip(arms, (2, 1))):
                src = bank(rng, source[a], int(starts))
                admitted = src[:, 1, target]
                # Match the cold host flux to the one-half emitting-source admission.
                fed = rng.binomial(admitted, .5) if a else admitted
                readings = np.array([bank(rng, joint[a], int(n)) for n in fed])
                records.append(dict(source=src.tolist(), fed=fed.tolist(), events=readings.tolist()))
            both = sum(np.array(r['events']) for r in records)
            moved = both[:, :, :, 1, :].sum(axis=(0, 1, 2))
            intervals = [limits(int(n), int(moved.sum())) for n in moved]
            assert all(max(p[0], h[0]) <= min(p[1], h[1]) for p,h in zip(prediction, intervals))
            rows.append(dict(upper_weight=upper_weight, preparation=prep, records=records,
                             moved=moved.tolist(), prediction=np.asarray(prediction).tolist(),
                             held=np.asarray(intervals).tolist()))
        assert rows[1]['held'][terminal][1] < rows[0]['held'][terminal][0]
        stations.append(dict(seed=seed, calibration=np.asarray(calibration).tolist(), rows=rows))
    return dict(original_starts=N, role_order=order, stations=stations)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    data = json.dumps(run(), separators=(',', ':'), allow_nan=False) + '\n'
    path = HERE / 'transfer_counts.json'
    if parser.parse_args().write:
        path.write_text(data)
    elif data != path.read_text():
        raise SystemExit('Tagged-transfer records differ')
