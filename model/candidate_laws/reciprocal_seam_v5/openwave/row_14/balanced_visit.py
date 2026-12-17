"""Two opposed companion transfers with the same pre-visit question on all arms."""

import json

import numpy as np

from . import uniform as u

HERE = u.profile.HERE
LAYERS = u.split_cost.LAYERS


def delayed(g, x):
    """Diagonal limits on the two parked sectors, without selecting a final order."""
    by_destination = []
    for companion in (4, 5):
        keep = np.repeat(g.data[0][:, 9] == companion, 5)
        steps = [
            (g.layer(k)[keep][:, keep], g.generator(k)[keep][:, keep]) for k in LAYERS
        ]
        a, b, c, d = (gate for gate, _ in steps)
        v = u.bounds(d @ c @ b @ a)
        weights = abs(x[keep].conj().T @ v) ** 2
        price = np.zeros(len(v))
        for gate, h in steps:
            price += (v.conj() * (h @ v)).sum(0).real
            v = gate @ v
        by_destination.append((weights @ price, weights.sum(1)))
    scores, prob = np.array(by_destination).transpose(1, 0, 2)
    np.testing.assert_allclose(prob.sum(0), 1, atol=1e-11, rtol=0)
    # Each bank has N parked, P parked, N opened, P opened.
    conditional = (scores[:, 2::4] / prob[:, 2::4], scores[:, 3::4] / prob[:, 3::4])
    return scores.sum(0), np.stack(conditional, axis=0).transpose(2, 0, 1)


def report():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, LAYERS))))
    ref = json.loads((HERE / "profile.json").read_bytes())
    assert ref["manifest"] == reg["manifest"]
    g = u.profile.source.guide(False)
    u.embedding(g)
    a, b, c, d = (g.layer(k) for k in LAYERS)
    opened = g.layer(reg["layers"][2])
    e1, e7, e8 = np.repeat(g.data[3][:, [1, 7, 8]], 5, axis=0).T
    launch = []
    for arm, companion in (("N", 4), ("P", 5)):
        shift = ref[arm]["duration_and_phase"][1]
        setting = {"unit": ref["unit"], arm: {"phase": shift}}
        launch.append(u.profile.line(g, setting, arm, companion)[0])
    before = b @ (a @ np.column_stack(launch))
    before[e7 != 3] = 0
    admission = (abs(before) ** 2).sum(0)
    before /= np.sqrt(admission)
    free = opened @ before

    def odd(j, x):
        return (abs(x - g.gates[j][0] @ x) ** 2).sum(0) / 4

    def read(x):
        return u.record(np.stack([abs(x.T) ** 2 @ e8**2, odd(8, x)]))

    x = d @ np.column_stack([c @ before, free])
    trials = np.column_stack([x, x * np.where(e1 % 2, -1, 1)[:, None]])
    total, conditional = delayed(g, trials)
    fifth = a @ trials
    sixth = b @ fifth
    label7 = np.repeat(g.data[0][:, 7], 5)
    return {
        "manifest": reg["manifest"],
        "guide_sha256": ref["guide_sha256"],
        "homes": reg["holders"],
        "layers_open": reg["layers"],
        "unit": u.UNIT,
        "guard_N_P": u.record(admission),
        "square_odd_at_2": read(before),
        "square_odd_at_3_open": read(free),
        "rows": ["ordinary", "flip_E1_odd_after_D"],
        "columns": ["N_park", "P_park", "N_open", "P_open"],
        "five_lower_at_7": u.record((abs(fifth.T) ** 2 @ (label7 == 5)).reshape(2, 4)),
        "six_E7_eq_6": u.record((abs(sixth.T) ** 2 @ (e7 == 6)).reshape(2, 4)),
        "delayed": u.record(total.reshape(2, 4)),
        "conditional_open_start_by_destination_N_P": u.record(conditional),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
