"""Challenge the phase detector on the same visits used for the current."""

from collections import Counter
import json
from pathlib import Path
import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from .. import clock, law
from ..electric_response.records import Panel
from .challenge import identify
from .read import delivery
from .run import BOOKINGS, CHALLENGE, SOURCES, HANDS, polarity


def arrivals(p):
    """The mover came from a single address and can be followed to its next visit."""
    k, e = np.nonzero(p.undisturbed())
    mark = p.mark[k, e]
    side = (p.winner[k, e] * mark < 0).astype(int)
    dst = p.mesh.pair[e, side]
    src = p.mesh.pair[e, 1 - side]
    slot = p.mesh.slot[e, 1 - side]
    before = p.words[src, k]
    a, b, u = before // 27, before // 9 % 3, before // 3 % 3
    ambiguous = (a != u) | ((a == b) & (a != 1))
    ok = ~np.any(ambiguous & (np.arange(3) < slot[:, None]), axis=1)
    ok &= (k >= 2) & (k < clock.STOP)
    if np.any((p.words[dst, k, -1] // 3 % 3 - 1) != mark):
        raise ValueError("Lost arrival")
    return k[ok], dst[ok], mark[ok]


def carry(turn, link, other):
    """Outward maps in the two declared home frames."""
    return np.stack((link @ turn, turn @ link, turn, other @ turn))


def forecasts(p, drive, *, check=False):
    """Use only the delivered comparisons. Reconstruct both hands and four alternatives."""
    m = p.mesh
    stop = min(len(p.close), clock.STOP)
    n = len(m.pair)
    # The two candidate pulses run on the SAME observed allocations and turns.
    field = np.zeros((2, n, 5, 5), complex)
    hands = np.tile(reader.RESET, (4, 2, m.n, 1))
    result = np.zeros((stop, 4, 2, m.n))
    if check:
        mesh = connection.Mesh(p.info)
        np.testing.assert_array_equal(mesh.ends, m.pair)
    for k in range(stop):
        if check:
            hands[:, 0] = hands[:, 0] @ law.STEP.T
            hands[:, 1, :, 3:] *= np.exp(-1j * clock.LOW)
            turns = connection.turns(m.port, 2 * p.contrast[k])
        else:
            v = hands[:, 0, :, :3]
            fixed = v @ clock.AXIS
            v[:] = fixed + (v - fixed) * np.exp(-1j * clock.LOW)
            hands[:, :, :, 3:] *= np.exp(-1j * clock.LOW * np.array([clock.RHO, 1]))[
                None, :, None, None
            ]
            turns = reader.pulses(ports.H[m.port], p.contrast[k] / np.sqrt(3))
        if k == 0:
            links = np.stack([turns, turns])
        swap = p.odd[k] & (p.flux[k] != 0)
        for group in m.visits:
            i, j = m.pair[group].T
            t = turns[group]
            u, w = links[:, group]
            a, b = hands[:, :, i, :, None], hands[:, :, j, :, None]
            fwd = carry(t, u, w)
            rev = carry(reader.adjoint(t), reader.adjoint(u), reader.adjoint(w))
            moving = swap[group, None, None]
            hands[:, :, i, :] = np.where(moving, rev[:, None] @ b, t @ a)[..., 0]
            hands[:, :, j, :] = np.where(
                moving, fwd[:, None] @ a, reader.adjoint(t) @ b
            )[..., 0]
        amp = hands[..., 0] + np.where(np.arange(m.n) % 2, -1j, 1) * hands[..., 3]
        result[k] = abs(amp) ** 2 / 2
        codes = p.words[:, k]
        ask = np.any(codes // 27 != codes // 3 % 3, axis=1)
        hands[:, :, ask] = reader.RESET
        if k == stop - 1:
            break
        for arm in range(2):
            if check:
                links[arm], field[arm] = mesh.step(links[arm], field[arm], p.flux[k])
            else:
                _, gradient = reader.loops_and_gradient(m, links[arm])
                field[arm] += p.flux[k, :, None, None] * reader.Y - reader.H * gradient
                links[arm] = links[arm] @ reader.drift(field[arm])
            if k == 0:
                field[arm] += drive[arm, :, None, None] * reader.Y
    if not np.all(np.isfinite(result)) or result.max() > 1 + 1e-10:
        raise ArithmeticError("Invalid hand prediction")
    return result


def compare(info, tape, signal=None, *, panel=Panel):
    words = sphere._codes(info)
    ask = (words // 27 != words // 3 % 3).reshape(len(words), -1, 3).any(axis=2).T
    p = panel(info, tape, ask)
    k, dst, mark = arrivals(p)
    if not ask[k, dst].all() or len(set(zip(k, dst))) != len(k):
        raise ValueError("Missing or repeated sign")
    drive = np.zeros((2, len(p.mesh.pair)))
    if signal is not None:
        pulse = signal * p.drive()
        score = identify(p.opening[1], p.close[0], pulse)
        if abs(score) <= np.log(1000):
            raise ValueError("Source unresolved")
        drive[int(score < 0)] = pulse
    pred = forecasts(p, drive)[k, :, :, dst]
    other = forecasts(p, drive, check=True)[k, :, :, dst]
    np.testing.assert_allclose(pred, other, rtol=0.0, atol=1.0e-7)
    return k, dst, mark, pred


def score(pred, hand, sign):
    """Conservative numerical allowance on both sides of each likelihood ratio."""
    if not np.isin(sign, [-1, 1]).all():
        raise ValueError("Broken hand record")
    probs = np.where(sign[:, None, None] > 0, pred, 1 - pred)
    correct = probs[:, 0, hand]
    if np.any(correct <= 1.0e-7):
        raise ArithmeticError("Unresolved likelihood")
    log = np.log(correct - 1.0e-7)
    rivals = dict(
        reverse=probs[:, 1, hand],
        omit=probs[:, 2, hand],
        other_hand=probs[:, 0, 1 - hand],
        other_source=probs[:, 3, hand],
    )
    return dict(
        n=len(sign),
        **{
            name: float((log - np.log(np.minimum(1, value + 1.0e-7))).sum())
            for name, value in rivals.items()
        },
    )


def run(root, challenge):
    arms = SOURCES if challenge else ("pair",)
    ledger = json.loads((root / "manifest.json").read_bytes())
    rows = {}
    for level, seed in (CHALLENGE if challenge else BOOKINGS):
        for arm in arms:
            batch = {}
            files = []
            name = f"L{level}-{seed}"
            for hand in HANDS:
                label = f"{name}-{hand}-{arm}"
                batch[hand] = delivery(
                    root / "records" / label, ledger[label], level, seed
                )
                files.append(
                    [ledger[label]["files"][k] for k in ("pass.npz", "home.json")]
                )
            if files[0] != files[1]:
                raise ValueError("Different controls")
            k, dst, mark, pred = compare(
                *batch["spindle"][:2], polarity(seed) if challenge else None
            )
            for i, hand in enumerate(HANDS):
                for m, tag in ((-1, "vacancy"), (1, "double")):
                    sel = mark == m
                    row = score(pred[sel], i, batch[hand][2][k[sel], dst[sel]])
                    if not challenge:
                        del row["other_source"]
                    key = f"{arm}-{hand}-{tag}"
                    rows.setdefault(key, Counter()).update(row)
    for key, v in rows.items():
        print(key, {k: round(x, 3) for k, x in v.items()}, flush=True)
    (root / "phase.json").write_bytes((json.dumps(rows, indent=2) + "\n").encode())


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("quiet", type=Path)
    parser.add_argument("challenge", type=Path)
    args = parser.parse_args()
    run(args.quiet, False)
    run(args.challenge, True)
