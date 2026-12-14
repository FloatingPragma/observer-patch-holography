"""A supplied neutral tests the hidden history under the registered visits."""

from itertools import pairwise, product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import history_control as h, shared_relays, star_placement
from ...dynamics import Sector
from ... import source

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**11
PATH = (291, 290, 481, 483, 480)
ORDER = (2, 3, 0, 1)
EDGES = [list(pairwise(PATH))[j] for j in ORDER]
FLUX = [4, -1, 2, 3]


def sector(word):
    return Sector(EDGES, dict(zip(PATH, word, strict=True)), FLUX)


def reduced(state):
    """The colour formerly at 483 is held at 482 and never measured."""
    return np.trace(state.reshape((3,) * 10), axis1=3, axis2=8).reshape(81, 81)


def run(state, tag=4):
    rho = reduced(state)
    words = [w[:3] + (tag, w[3]) for w in product((1, 2, 3), repeat=4)]
    bank = {v: i for i, v in enumerate(words)}
    seen = set()
    path_rates = np.zeros((4, 5))
    field = np.zeros(4)
    forgotten = np.zeros(5)
    for word in words:
        if word in seen:
            continue
        s = sector(word)
        keys = [s.owners.index(i) for i in PATH]
        labels = [tuple(w[j] for j in keys) for w in s.words]
        seen.update(labels)
        indices = [j for j, w in enumerate(labels) if w in bank]
        launch = [bank[labels[i]] for i in indices]
        v = np.eye(len(labels))[:, indices]
        q = rho[np.ix_(launch, launch)]
        position = np.array([[int(t == tag) for t in w] for w in labels])
        cut = np.array([f[0] for f in s.fluxes])
        assert np.array_equal(cut, 4 - position[:, :3].sum(axis=1))
        a, b = (expm(-1j * s._generator(layer)) for layer in s.layers)
        for n, gate in enumerate((a, b, a, None)):
            p = np.sum(v.conj() * (v @ q), axis=1).real
            path_rates[n] += p @ position
            field[n] += p @ cut
            if n == 1:
                # Copy the E(481,483) bit and average both outcomes.
                for k in (3, 4):
                    y = a @ b @ (v * (cut == k)[:, None])
                    forgotten += np.sum(y.conj() * (y @ q), axis=1).real @ position
            if gate is not None:
                v = gate @ v
    assert len(seen) == 405
    return path_rates, field, forgotten


def encode(x):
    return np.rint(np.asarray(x) * UNIT).astype(int).tolist()


def read():
    chart = shared_relays.preparation(4)
    star = json.loads(star_placement.OUT.read_bytes())
    assert chart["holders"] == list(PATH)
    assert [chart["field"][i] for i in ORDER] == FLUX
    assert sorted(range(4), key=chart["priorities"].__getitem__) == list(ORDER)
    assert star["archive_sha256"] == chart["archive_sha256"]
    assert star["star"]["sites"][:4] == [483, 481, 480, 482]
    assert star["star"]["hub_priorities"] == [1, 2, 3]
    phi = shared_relays.POTENTIAL[4]
    assert phi[483] - phi[482] == 6
    assert 482 not in chart["positive"] + chart["negative"]
    states, _ = h.distributions()
    trials = {}
    for name, rho in zip(("minus", "reference", "plus"), states, strict=True):
        rates, field, forgotten = run(rho)
        trials[name] = dict(
            position=encode(rates),
            cut=encode(field),
            unread_cut_at_one=encode(forgotten),
        )
    return dict(
        chart=chart,
        hidden_sha256=source.digest(h.OUT),
        unit=UNIT,
        counts=[0, 1, 2, 3],
        booking=[483, 482, 6, 5],
        trials=trials,
        transverse_signal=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
