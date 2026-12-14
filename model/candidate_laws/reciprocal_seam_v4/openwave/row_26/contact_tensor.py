"""Three local stress components and a second entropy measurement across the guide."""

import json
from math import log
from pathlib import Path
import numpy as np

from . import contact_clock as j
from . import word_survey as survey
from . import stress_balance as sb

OUT = Path(__file__).with_suffix(".json")
c = j.c
reg = sb.r
pack = c.pack
SCALE = 600


def pairs(rho):
    """The local terminal comparisons in regional.channels, before the last test."""
    turn = np.eye(9) - (1 + 1j) * c.ODD
    region = c.m.t.src.o.region
    out = [region(rho, 0, 2)]
    for i in range(3):
        part = region(rho, i, 3)
        first, last = np.kron(turn, np.eye(3)), np.kron(np.eye(3), turn)
        if i == 1:
            first = last
        part = (first @ part @ first.conj().T).reshape(3, 3, 3, 3, 3, 3)
        out.append(region(rho, i + i % 2, 2))
        out.append(
            np.einsum("abcdec->abde", part).reshape(9, 9)
            if i == 1
            else np.einsum("abcadf->bcdf", part).reshape(9, 9)
        )
    return np.array(out + [region(rho, 3, 2)])


def pulses():
    """Single negative pulse. Keep the ray as a known setting."""
    gate = np.eye(9) - (1 + 1j) * c.ODD
    data = []
    for axis, (_, minus) in c.m.kicks():
        u = gate @ np.kron(np.eye(3), minus)
        hit = u.conj().T @ np.kron(axis, np.eye(3)) @ u
        data.append([hit, np.eye(9) - hit])
    return np.array(data)


def reports(rho, layers, operators):
    """Three separately prepared comparisons. All returns within two visits."""
    local, phase, tag = operators
    a, b = layers
    inputs = pairs(rho)
    tables = c.probabilities(inputs, local)[:, 0, :, 0]
    bulk = np.stack([tables[..., 1], tables[..., 0] + tables[..., 2]], axis=-1)
    # Remote trials. Use the undisturbed first active links, or the second
    # active right-end link after a full A. Other cases use two-hop tags.
    fresh = c.release(rho, (a, b), 2)
    flip = np.arange(9).reshape(3, 3).T.ravel()
    remote = []
    for i in (0, 0, None, 1, None, 1, 2, None):
        remote.append(
            None if i is None else np.einsum("abij,ji->ab", phase, fresh[i]).real
        )

    gate = np.eye(9) - (1 + 1j) * c.ODD
    for path, slot in ((0, 4), (1, 2), (2, 7)):
        sample = rho
        if path != 2:
            other = (
                np.kron(gate, np.eye(27))
                if path == 1
                else np.kron(np.eye(9), np.kron(gate, np.eye(3)))
            )
            sample = other @ rho @ other.conj().T
        contact = c.m.t.src.o.region(sample, 3 if path == 2 else 1, 2)
        if path == 1:
            contact = contact[np.ix_(flip, flip)]
        remote[slot] = survey.hit(contact, tag)
    return bulk, remote


def mean_h(a):
    return -float(np.sum(a * np.log(np.maximum(a, 1e-300))) / len(a))


def slope(a, b):
    return -float(np.sum((a - b) * np.log(b)) / len(a))


def combine(a, b):
    return np.array([slope(x, y) for x, y in zip(a, b, strict=True)])


def read():
    ref, high, layers, _ = j.prepare()
    operators = c.effects(), pulses(), survey.meter()
    base, received = reports(ref, layers, operators)
    assert abs(base - [1 / 9, 2 / 9]).max() < 1e-13
    for row in received:
        blank = [1 / 3, 2 / 3] if row.shape[1] == 2 else [0.5, 0.25, 0.25]
        assert abs(row - blank).max() < 1e-13
    rows = {}
    weights = np.array([sb.tickets(v) for v in sb.SPEED]) / SCALE
    for name, rho in {"odd_pair": high, **dict(c.prepare())}.items():
        local, remote = reports(rho, layers, operators)
        gain = combine(local, base)
        loss = combine(remote, received)
        assert abs(gain + loss).max() < 1e-12
        odd = reg.channels(rho)[:, -3:].sum(axis=1)
        assert abs(gain - log(2) / 4 * (odd - 1 / 3)).max() < 1e-12
        deficit = np.array(
            [
                mean_h(u) - mean_h(v) + mean_h(x) - mean_h(y)
                for u, v, x, y in zip(base, local, received, remote, strict=True)
            ]
        )
        assert deficit.min() > -1e-12

        rows[name] = dict(
            odd=pack(odd),
            receiver=pack([r[:, 0].mean() for r in remote]),
            entropy=pack(weights @ gain),
            remote=pack(weights @ loss),
            gap=pack(weights @ deficit),
        )
    return dict(
        chart=c.m.t.src.shared_relays.preparation(4),
        scale=c.UNIT,
        settings=pack(sb.SPEED),
        trials=rows,
        geometric_area=None,
        proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
