"""Read the opening vacancy's first active hand from a verified Reply delivery.

The prediction conditions on the appointments, load comparisons and opening
contrasts through the detector write. It gets no hand outcomes. The stop
controls remove a free turn only on the traced hand, keeping that record
fixed. They are conditional calculations on the same settled sphere.
"""

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import reader as field
from ...unison_spindle.law import STEP


ORIGIN = 17
STOPS = {"p": (), "stop3": (3,), "stop4": (4,), "stop34": (3, 4)}


def _probabilities(hands, site):
    """Read the parity analyser. Dephase between the triplet and doublet."""
    norm = np.sum(abs(hands) ** 2, axis=0)
    if not np.allclose(norm, 1, atol=1e-9, rtol=0):
        raise ArithmeticError("carrier lost normalization")
    a, b = hands[0], hands[3] * (-1j if site % 2 else 1)
    positive = abs(a + b) ** 2 / 2
    result = {k: float(min(x, 1)) for k, x in zip(STOPS, positive, strict=True)}
    # All rotations and transports preserve the two blocks up to this read.
    result["dephase"] = float((abs(a[0]) ** 2 + abs(b[0]) ** 2) / 2)
    return result


def _gains(mesh, lab, words, contrast):
    """Use both endpoints of each physical edge in this write's slot order."""
    i, j = mesh.pair.T
    low = lab[i] == j[:, None]
    high = lab[j] == i[:, None]
    if not (np.all(low.sum(1) == 1) and np.all(high.sum(1) == 1)):
        raise ValueError("missing reciprocal appointment")
    w = words[i, low.argmax(1)]
    a, b, x, y = w // 27, w // 9 % 3, w // 3 % 3, w % 3
    if np.any(a > 2) or np.any(words[j, high.argmax(1)] != 27 * b + 9 * a + 3 * y + x):
        raise ValueError("inconsistent contact")
    if not np.all(np.isfinite(contrast)) or np.any(contrast == 0):
        raise ValueError("invalid opening contrast")
    if np.any(x + y != a + b) or np.any(
        x != (a + b) // 2 + (a + b) % 2 * (contrast > 0)
    ):
        raise ValueError("split disagrees with the offers")
    return x - a


def forecast(info, tape):
    """Forecast the first sign on the hand opening at 17, or censor at end.

    t is the one-based active write and j is the detector. path lists the
    closing home of the hand after each write. cancelled identifies the first
    opposite encounter as [write, home, zero-based slot, peer]. moves counts
    transfers of the vacancy before that encounter. A prior like encounter
    makes the identity of the vacancy ambiguous even if the hand can be traced.
    The opening calibration for this hand is the standard preparation.
    """
    mesh = field.layout(info)
    load = np.asarray(info["initial_loads"], dtype=int)
    site = ORIGIN
    if site >= mesh.n or load[site] != 0:
        raise ValueError("the opening at 17 must be a vacancy")
    edges = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    # Unpack and authenticate once. Never use final loads, seals, seeds or signs.
    journal = sphere._codes(info).reshape(mesh.n, -1, 3)
    hands = np.repeat(field.RESET[:, None], len(STOPS), axis=1)
    state = dict(origin=site, path=[], cancelled=None, like=False, moves=0)
    for t, row in enumerate(journal.transpose(1, 0, 2), 1):
        words = row.astype(int)
        lab = tape["lab"][t - 1]
        contrast = tape["lo"][t - 1] - tape["hi"][t - 1]
        gain = _gains(mesh, lab, words, contrast)
        old, new = words // 27, words // 3 % 3
        if np.any(old[:, 0] != load) or np.any(old[:, 1:] != new[:, :-1]):
            raise ValueError("discontinuous local loads")
        load = new[:, -1]
        turns = field.pulses(ports.H[mesh.port], np.sqrt(field.S) * contrast / 2)
        if t == 1:
            links = turns.copy()
            electric = np.zeros_like(links)

        advance = [t not in stopped for stopped in STOPS.values()]
        hands[:, advance] = STEP @ hands[:, advance]
        slot = 0
        visited = set()
        while slot < 3:
            peer = int(lab[site, slot])
            e = edges[min(site, peer), max(site, peer)]
            if e in visited:
                raise ValueError("cyclic appointment path")
            visited.add(e)
            low = site < peer
            hands = (turns[e] if low else turns[e].conj().T) @ hands
            a, b = old[site, slot], words[site, slot] // 9 % 3
            if state["cancelled"] is None:
                if a != 0:
                    raise ValueError("lost vacancy before cancellation")
                if b == 0:
                    state["like"] = True
                if b == 2:
                    state["cancelled"] = [t, site, slot, peer]
            elif a != 1:
                raise ValueError("lost the hand after cancellation")
            if (a + b) % 2 and gain[e]:
                if state["cancelled"] is None:
                    state["moves"] += 1
                hands = (links[e] if low else links[e].conj().T) @ hands
                site, slot = peer, lab[peer].tolist().index(site)
            slot += 1

        state["path"].append(site)
        read = load[site] == 1 and np.any(old[site] != new[site])
        if read != (state["cancelled"] is not None):
            raise ValueError("first active read and cancellation disagree")
        if read:
            return dict(**state, t=t, j=site, **_probabilities(hands, site))
        if load[site] != 0:
            raise ValueError("lost vacancy at close")

        # Only earlier gains enter a transported hand's link at the next write.
        _, gradient = field.loops_and_gradient(mesh, links)
        electric += gain[:, None, None] * field.Y - field.H * gradient
        links = links @ field.drift(electric)

    return dict(**state, t=None, j=None, **dict.fromkeys(STOPS), dephase=None)
