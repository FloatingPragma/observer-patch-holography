"""Independent first-write circuit, offer/clock replay and product likelihood audit.

Seeds are used only in the preparation and random-draw checks. The calibration
takes exclusively delivered words, first pulses and second loop reports.
"""

import json
import sys
from math import log
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_spindle import law as spindle
from ...unison_weave.law import PLUS, setup
from .. import law
from . import settle as s


def circuit(info, tape, hands, seed, launch, forward):
    level = info["level"]
    n = len(info["faces"])
    r, v, u, d, h, z = s.design(level)
    a, b = r[0], r[len(r) // 2]
    mesh = connection.Mesh(info)
    pair = mesh.ends
    # Audit the design against actual ranks and both words, independently of
    # the service layers. Disjoint contacts commute in this sequential check.
    draw = np.random.default_rng(seed)
    draw.integers(7, size=n)
    tickets = draw.permutation(n)
    top = r[1::2] + r[::2]
    expected = top + sorted(set(range(n)) - set(r), key=lambda k: -int(tickets[k]))
    ballot = np.array(info["ballots"])
    np.testing.assert_array_equal(np.argsort(-ballot), expected)
    levels = np.ones(n, int)
    levels[[a, d, u]] = 2
    levels[[v, z]] = 0
    np.testing.assert_array_equal(levels, info["initial_loads"])
    neighbors = info["neighbors"]
    for j, i in enumerate(r):
        assert set(neighbors[i]) & set(r) == {r[j - 1], r[(j + 1) % len(r)]}
        expected = [r[j - 1], r[(j + 1) % len(r)]]
        assert tape["lab"][0, i, :2].tolist() == (expected if j else expected[::-1])
    # The conditional first orders preserve the unordered normal pairs.
    raw = draw.normal(size=(2, len(pair))) * np.sqrt(6.0)
    first = np.stack((tape["lo"][0], tape["hi"][0]))
    np.testing.assert_array_equal(np.sort(raw, axis=0), np.sort(first, axis=0))
    masks = {}
    for i in [v, u, b, d, z]:
        for j in neighbors[i]:
            masks[tuple(sorted((i, j)))] = j if i in (v, z) else i
    for i, j in zip(r, r[1:] + [a], strict=True):
        masks[tuple(sorted((i, j)))] = (
            i if (i == a and not launch) or (i == b and not forward) else j
        )
    order = sorted(
        range(len(pair)),
        key=lambda e: sorted(ballot[pair[e]], reverse=True),
        reverse=True,
    )
    turns = expm(
        1j
        * ports.H[setup(info)[-1]]
        * ((first[0] - first[1]) / np.sqrt(12))[:, None, None]
    )
    hand = np.tile(expm(-1j * np.pi / 6 * spindle.G) @ PLUS, (n, 1))
    who = np.arange(n)
    slot = np.zeros(n, int)
    words = sphere._codes(info).reshape(n, -1, 3)[:, 0].astype(int)
    flights = []
    for e in order:
        i, j = pair[e]
        assert tape["lab"][0, i, slot[i]] == j and tape["lab"][0, j, slot[j]] == i
        winner = i if first[0, e] > first[1, e] else j
        if (i, j) in masks:
            assert winner == masks[(i, j)]
        else:
            np.testing.assert_array_equal(first[:, e], raw[:, e])
        x, y = levels[i], levels[j]
        total = x + y
        after = total // 2 + int(total % 2 == 1 and winner == i)
        other = total - after
        assert words[i, slot[i]] == 27 * x + 9 * y + 3 * after + other
        assert words[j, slot[j]] == 27 * y + 9 * x + 3 * other + after
        levels[i], levels[j] = after, other
        slot[[i, j]] += 1
        # On the first write each transported hand sees the same matrix
        # twice, once as a pulse and once on the crossing.
        f = turns[e]
        left, right = f @ hand[i], f.conj().T @ hand[j]
        if total % 2 and x != after:
            left, right = f.conj().T @ right, f @ left
            who[i], who[j] = who[j], who[i]
            flights.append((int(i), int(j)) if x > after else (int(j), int(i)))
        hand[i], hand[j] = left, right
    assert np.all(slot == 3)
    legs = len(r) if launch and forward else len(r) // 2 if launch else 0
    assert flights == list(zip(r[:legs], (r[1:] + [a])[:legs]))
    if launch and forward:
        assert who[a] == a and who[b] == r[len(r) // 2 + 1]
    # One trigger per changed home ending single, after every local contact.
    ask = ((words // 27 != words // 3 % 3).any(1)) & (levels == 1)
    prob = abs(hand[:, 0] + np.where(np.arange(n) % 2, -1j, 1) * hand[:, 3]) ** 2 / 2
    toss = np.random.default_rng([seed, 638]).random(int(ask.sum()))
    expected = np.zeros(n, int)
    expected[ask] = np.where(toss < prob[ask], 1, -1)
    np.testing.assert_array_equal(hands[0], expected)
    return dict(
        A=a,
        B=b,
        transfers=len(flights),
        first_conditioned=len(masks),
        A_hand_origin=int(who[a]),
        B_hand_origin=int(who[b]),
        resets=int(ask.sum()),
        read=[int(hands[0, k]) for k in (a, b)],
        p_plus=[float(prob[k]) if ask[k] else None for k in (a, b)],
    )


def fit(info, tape):
    """Scan by repeated equal increments. No field eigenbasis or fitted phase."""
    mesh = connection.Mesh(info)
    a, b = mesh.ends.T
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3)[:, 0].astype(int)
    w = words[b, (tape["lab"][0, b] == a[:, None]).argmax(1)]
    gain = w // 27 - w // 3 % 3
    keep = np.ones(mesh.size, bool)
    for v, edges, back in mesh.rings:
        keep[v] = (gain[edges] * (1 - 2 * back)).sum(1) == 0
    pulse = (tape["lo"][0] - tape["hi"][0]) / np.sqrt(12)
    u = expm(1j * ports.H[setup(info)[-1]] * pulse[:, None, None])
    force = mesh.force(u)
    observed = tape["rate"][1, keep]

    def loss(links):
        err = connection.channels(mesh.loops(links))[keep] - observed
        return float(np.sum(err * err) / 6)

    def point(x):
        return loss(u @ expm(-x * force))

    # The scalar kick cancels exactly on the retained loops.
    step = 1 / 1296
    advance = expm(-step * force)
    state = u.copy()
    scores = []
    for k in range(865):
        scores.append(loss(state))
        state = state @ advance
    errors = max(abs(scores[j] - point(j * step)) for j in (0, 144, 864))
    scores = np.array(scores)
    k = int(np.argmin(scores))
    fit = minimize_scalar(
        point,
        method="bounded",
        bounds=(max(0, k - 1) * step, min(864, k + 1) * step),
        options={"xatol": 1e-10},
    )
    bound = 0.0
    for block, col, m in [(slice(3), 0, 3), (slice(3, 5), 2, 2)]:
        speed = np.linalg.norm(force[:, block, block], ord=2, axis=(1, 2))
        radius = np.zeros(mesh.size)
        for v, edges, _ in mesh.rings:
            radius[v] = speed[edges].sum(1)
        size = np.hypot(observed[:, col], observed[:, col + 1])
        bound += float(((m * size + 2 * m * m) * radius[keep] ** 2).sum() / 3)
    safe = bound * step**2 / 8 + 1e-5
    active = np.minimum(scores[1:], scores[:-1]) - scores[144] <= log(300) + safe
    idx = np.flatnonzero(active)
    assert errors < 1e-6 and np.all(np.diff(idx) == 1)
    return dict(
        corners=int(keep.sum()),
        reference_chi2=2 * scores[144],
        grid_best=k * step,
        local_best=float(fit.x),
        best_log_advantage=scores[144] - float(fit.fun),
        retained=[idx[0] * step, (idx[-1] + 1) * step],
        allowance=safe,
        direct_error=errors,
    )


def local_comparisons(level, deliveries):
    """Hold the near choice fixed and toggle the far choice at both ends.

    The loops and close are measured *after* contacts, not advance cues.
    The close has common noise across arms and reuses the transfer gain.
    """
    info = deliveries[0, 0][0]
    mesh = connection.Mesh(info)
    ring = s.design(level)[0]
    result = {}
    for name, home in [("A", ring[0]), ("B", ring[len(ring) // 2])]:
        edges = np.flatnonzero((mesh.ends == home).any(1))
        corners = info["faces"][home]
        for bit in (0, 1):

            def view(other):
                log, tape, _ = deliveries[(bit, other) if name == "A" else (other, bit)]
                row = sphere._codes(log)[home, :3]
                return (
                    row,
                    tape["lo"][0, edges],
                    tape["hi"][0, edges],
                    tape["rate"][0, corners],
                    tape["close"][0, edges],
                )

            lo, hi = view(0), view(1)
            for i in (1, 2, 3):
                np.testing.assert_array_equal(lo[i], hi[i])
            # 52 is the incoming side of a transfer from a double.
            slot = 1 if name == "A" else 0
            responds = name == "B" or bool(bit)
            assert lo[0][slot] != 52 and (hi[0][slot] == 52) == responds
            np.testing.assert_array_equal(lo[0][:slot], hi[0][:slot])
            delta = float(np.max(np.abs(lo[4] - hi[4])))
            assert abs(delta - int(responds)) < 1e-12
            result[f"{name}{bit}"] = dict(
                words=[lo[0].tolist(), hi[0].tolist()], max_close_change=delta
            )
    return result


def report(root):
    manifest = root / "manifest.json"
    if s.digest(manifest) != s.digest(s.HERE / "manifest.json"):
        raise ValueError("wrong manifest")
    cases = json.loads(manifest.read_bytes())["cases"]
    results = {}
    panels = {}
    for key, (level, seed, a, b) in s.BOOK.items():
        row = cases[key]
        src = root / key
        if any(s.digest(src / k) != h for k, h in row["files"].items()):
            raise ValueError("receipt mismatch")
        with np.load(src / "pass.npz") as f, np.load(src / "versions.npz") as g:
            sample = json.loads((src / "home.json").read_bytes()), dict(f), dict(g)
        law.audit(*sample)
        base = None
        for seal in row["seals"]:
            info, tape, answers, actual = law.deliver(*sample, seal["receiver"])
            if actual != seal or "seed" in info:
                raise ValueError("bad receiver")
            if base is None:
                base = info, tape, answers
            else:
                assert info == base[0]
                for k, x in tape.items():
                    np.testing.assert_array_equal(x, base[1][k], strict=True)
                np.testing.assert_array_equal(answers, base[2])
        panels.setdefault(level, {})[a, b] = base
        result = circuit(*base, seed, a, b)
        assert [r["receiver"] for r in row["seals"]] == [
            0,
            len(info["faces"]) - 1,
            result["A"],
            result["B"],
        ]
        if a and b:
            result["scale"] = fit(info, tape)
        results[key] = result
    return dict(
        manifest=s.digest(manifest),
        cases=results,
        local={
            level: local_comparisons(level, panel) for level, panel in panels.items()
        },
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1, allow_nan=False))
