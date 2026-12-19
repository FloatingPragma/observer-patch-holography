"""Read previous settings and subsequent shared active outcomes in the same journal."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ...unison_loom import balance, connection, reader
from ...unison_weave.law import TEST
from .. import clock, clock_trial
from ..conditional_entropy import stock
from ..wall_clock import replication
from . import hands, records

WIDTH = 24


def paths(info, mesh, delta, gain, move, ask, spindle):
    """Propagate to the next read backwards, the input between resets forwards."""
    n = mesh.n
    step = hands.step(spindle)
    loops = connection.Mesh(info)
    np.testing.assert_array_equal(loops.ends, mesh.pair)
    turns = hands.pulse(mesh.port, delta)
    links = [turns[0]]
    field = np.zeros_like(links[0])
    for g in gain[:-1]:
        U, field = loops.step(links[-1], field, g)
        links.append(U)
    effects = np.empty((*gain.shape, 2), int)
    target = np.empty_like(ask, dtype=int)
    bras = np.empty((*ask.shape, 5), complex)
    out = np.full(n, -1)
    sense = np.zeros((n, 5), complex)
    for t in reversed(range(len(delta))):
        target[t] = out
        bras[t] = sense
        ids = np.flatnonzero(ask[t])
        out[ids] = t * n + ids
        sense[ids] = TEST[ids % 2].conj()
        for edges in reversed(mesh.visits):
            i, j = mesh.pair[edges].T
            effects[t, edges] = out[mesh.pair[edges]]
            swaps = edges[move[t, edges]]
            if len(swaps):
                a, b = mesh.pair[swaps].T
                gate = links[t][swaps]
                out[a], out[b] = out[b], out[a]
                sense[a], sense[b] = (
                    np.einsum("bi,bij->bj", sense[b], gate),
                    np.einsum("bi,bij->bj", sense[a], reader.adjoint(gate)),
                )
            gate = turns[t, edges]
            sense[i] = np.einsum("bi,bij->bj", sense[i], gate)
            sense[j] = np.einsum("bi,bij->bj", sense[j], reader.adjoint(gate))
        sense = sense @ step
    # A transported hand always resets. Only local propagation is needed here.
    state = np.tile(reader.RESET, (n, 1))
    before = np.empty_like(bras)
    for t in range(len(delta)):
        before[t] = state @ step.T
        state = before[t].copy()
        for edges in mesh.visits:
            i, j = mesh.pair[edges].T
            gate = turns[t, edges]
            state[i] = (gate @ state[i, :, None])[..., 0]
            state[j] = (reader.adjoint(gate) @ state[j, :, None])[..., 0]
        if np.any(~ask[t, mesh.pair[move[t]]]):
            raise ValueError("unread transport")
        state[ask[t]] = reader.RESET
    return before, bras, target, effects


def compatible(offered, contacts, target, effects):
    """Keep disjoint outcomes. No chosen settings enter another chosen forecast."""
    options = []
    for t, i in offered:
        y = target[t, i]
        if y < 0:
            continue
        affected = set(effects[t, contacts[i]].ravel()) - {y, -1}
        options.append((len(affected), -int(t), int(i), int(y), affected))
    taken = set()
    block = set()
    used = set()
    accepted = []
    for _, nt, i, y, other in sorted(options):
        angles = {(-nt, e) for e in contacts[i]}
        if y in taken or y in block or taken & other or angles & used:
            continue
        used.update(angles)
        taken.add(y)
        block.update(other)
        accepted.append((-nt, i, y))
    if not accepted:
        return None
    t, i, y = np.asarray(sorted(accepted)).T
    # Independent check on endpoint reads of each selected setting.
    for a, b, c in zip(t, i, y, strict=True):
        if (set(effects[a, contacts[b]].ravel()) & taken) - {c}:
            raise ArithmeticError("shared setting")
    return t, i, y


def inspect(info, tape, signs, spindle=True, *, calibration=None):
    mesh, gain, all_groups = stock.groups(info, tape)
    n = min(WIDTH, len(signs))
    delta = (tape["lo"][:n] - tape["hi"][:n]) / np.sqrt(12)
    book = stock.words(info, mesh)[:n]
    odd = book[:, :, :2].sum(axis=2) % 2
    move = (gain[:n] != 0) & (odd == 1)
    contacts, side = balance.endpoints(info)
    equal = (book[:, :, 0] == book[:, :, 1])[:, contacts]
    ask = signs[:n] != 0
    before, bras, target, effects = paths(
        info, mesh, delta, gain[:n], move, ask, spindle
    )
    ok = equal.all(axis=2)
    ok[0] = False
    eligible = {"calibration": list(zip(*np.nonzero(ok), strict=True)), "tip": []}
    for rows in all_groups.values():
        for t, (parent, f, *_) in zip(rows[0], rows[1], strict=True):
            if t >= n:
                continue
            (tip,) = set(mesh.pair[f]) - set(mesh.pair[parent])
            if equal[t, tip, :2].all():
                eligible["tip"].append((t, tip))
    # Second implementation reads all active sign probabilities in forward order.
    forward = clock.design(dict(info, passes=n), delta * np.sqrt(12), ask.astype(int))
    params = (clock.LOW, clock.RHO * clock.LOW) if spindle else (0.0, clock.LOW)
    expected = np.full(n * mesh.n, np.nan)
    expected[(forward["write"] - 1) * mesh.n + forward["receiver"]] = clock.chance(
        forward, *params
    )
    result = {}
    for label, candidates in eligible.items():
        chosen = compatible(candidates, contacts, target, effects)
        if chosen is None:
            continue
        t, i, y = chosen
        tip, port = before[t, i], mesh.port[contacts[i]]
        angles = side[i] * delta[t[:, None], contacts[i]]
        view = bras[t, i]
        outcome = signs[:n].ravel()[y]
        fire = ask[t, i]
        if np.any(y // mesh.n <= t) or not np.all(abs(outcome) == 1):
            raise ValueError("missing future reading")
        reset = abs(view @ reader.RESET) ** 2
        carry = hands.probability(tip, port, angles, view)
        pred = np.where(fire, reset, carry)
        np.testing.assert_allclose(pred, expected[y], rtol=0, atol=1e-7)
        if calibration is not None and label == "calibration":
            calibration(t, i, y, tip, port, angles, view, outcome)
        erased = hands.erase(tip, port, angles, view)
        other = np.vstack([np.where(fire, reset, erased), reset, carry])
        evidence = hands.ll(hands.smooth(pred), outcome > 0) - hands.ll(
            hands.smooth(other), outcome > 0
        )
        names = ("omit_1", "omit_2", "omit_3", "omit_all", "reset", "carry")
        result[label] = dict(
            offered=len(candidates),
            n=len(i),
            reset_count=int(fire.sum()),
            transported=int((y % mesh.n != i).sum()),
            positive=int((outcome > 0).sum()),
            error=float(max(abs(pred - expected[y]))),
            **dict(zip(names, evidence.sum(1).tolist(), strict=True)),
        )
    return result


def process(job):
    panel, key, base, row = job
    pin = None
    if base is None:
        _, pin, info, tape, signs, _ = replication.deliveries(row)
        signs = signs[:, :, 0]
    else:
        info, tape, signs = clock_trial.read(base, key, row)
    return panel, key, pin, inspect(info, tape, signs, panel != "sample_loom")


def pool(cases):
    out = {}
    for field in ("calibration", "tip"):
        rows = [r[field] for r in cases.values() if field in r]
        if rows:
            out[field] = {
                k: (max if k == "error" else sum)(z[k] for z in rows) for k in rows[0]
            }
    return out


def run(root, extra, workers):
    cases, control, pins = {}, {}, {}
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for panel, key, pin, row in executor.map(process, records.tasks(root, extra)):
            dest = control if panel == "sample_loom" else cases
            if key in dest:
                raise ValueError("duplicate")
            dest[key] = dict(panel=panel, **row)
            if pin is not None:
                pins[key] = pin, None
            print(panel, key, row.get("calibration", {}).get("n"), flush=True)
    replication.combine(pins, lambda z: len(z))
    if len(cases) != 176 or len(control) != 8:
        raise ValueError("missing bookings")
    panels = dict(all=pool(cases), loom=pool(control))
    for p in sorted({r["panel"] for r in cases.values()}):
        panels[p] = pool({k: v for k, v in cases.items() if v["panel"] == p})
    return dict(
        threshold=np.log(200 * 16 / 0.01), panels=panels, cases=cases, control=control
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("extra", type=Path)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    data = run(args.root, args.extra, args.workers)
    print(data["panels"]["all"])
    (records.HERE / "active.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
