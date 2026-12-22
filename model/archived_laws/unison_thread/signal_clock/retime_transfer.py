"""Carry one timing profile to independent archived owner records."""

import json
from pathlib import Path
import sys

import numpy as np

from ...chime import ports
from ...unison_spindle import law as clock
from ...unison_weave.law import PLUS
from ..last_clock import delivery, score
from . import retime as fit

HERE = Path(__file__).parent
WINDOWS = HERE / "terminal_pulses.npz"
digest = score.archive.digest


def select(f):
    return (f["reset"] < fit.FIRST) & (f["stop"] >= fit.LAST)


def extract(root, dest):
    saved = {}
    for key, f in score.read():
        info, tape, mask, seal, signs, active, roots = delivery.receive(root, key)
        homes, reset = delivery.residents(info, mask)
        owners = json.loads(score.SIGNS.read_bytes())["signs"][key]
        for a, b in [
            (f["homes"], homes),
            (f["reset"], reset),
            (f["seal"], seal[homes]),
            (list(owners.values()), signs[homes]),
        ]:
            np.testing.assert_array_equal(a, b)
        with np.load(score.SIGNS.with_suffix(".npz")) as proofs:
            np.testing.assert_array_equal(proofs[key + "-active"], active)
            np.testing.assert_array_equal(proofs[key + "-local"], roots[homes])
        h = homes[select(f)]
        if not len(h):
            continue
        # Compact incident settings after the last reset, in appointment order.
        ids = delivery.records.verify(info, tape)[:, h]
        z = (tape["lo"] - tape["hi"]) / np.sqrt(12)
        ang = np.take_along_axis(z[:, :, None], ids, axis=1)
        ang *= np.where(tape["lab"][:, h] > h[:, None], 1, -1)
        pos = delivery.setup(info)[-1][ids]
        live = np.arange(len(ang))[:, None] >= reset[select(f)]
        saved[key + "-port"] = pos[live].astype("u1")
        saved[key + "-angle"] = ang[live]
    np.savez_compressed(dest, **saved)


def probabilities(f, data, key):
    ids = select(f)
    h = f["homes"][ids]
    end = int(f["stop"])
    if not len(h):
        return np.empty((0, 2))
    reset = f["reset"][ids]
    rates = np.ones((end, 2))
    rates[fit.FIRST - 1 : fit.LAST, 1] += np.array(fit.NUM) / fit.DEN
    angles = data[key + "-angle"]
    who = data[key + "-port"]
    hands = np.tile(PLUS, (len(h), 2, 1))
    offset = 0
    for t, b in enumerate(rates):
        live = t >= reset
        n = int(live.sum())
        phase = np.exp(-1j * clock.THETA * b[:, None] * clock.FREQUENCIES)
        free = (clock.BASIS * phase[:, None, :]) @ clock.BASIS.conj().T
        u = (free @ hands[live, ..., None])[..., 0]
        for j in range(3):
            pos = who[offset : offset + n, j]
            amp = np.expm1(1j * angles[offset : offset + n, j])[:, None, None]
            pulse = np.eye(5) + amp * ports.P[pos] + amp.conj() * ports.Q[pos]
            u = u @ pulse.transpose(0, 2, 1)
        hands[live] = u
        offset += n
    if offset != len(angles) or angles.shape != who.shape:
        raise ValueError("suffix")
    count = f["seal"][ids].astype(int) - end
    phase = np.exp(-1j * clock.THETA * count[:, None] * clock.FREQUENCIES)
    hands = ((hands @ clock.BASIS.conj()) * phase[:, None, :]) @ clock.BASIS.T
    np.testing.assert_allclose(np.sum(abs(hands) ** 2, axis=2), 1, rtol=0, atol=1e-10)
    probs = (
        abs(hands[:, :, 0] + np.where(h % 2, -1j, 1)[:, None] * hands[:, :, 3]) ** 2 / 2
    )
    np.testing.assert_allclose(probs[:, 0], f["prob"][ids, 0], atol=1e-10, rtol=0)
    return probs


def summarize(rows):
    if not rows:
        return dict(n=0)
    y, p, q = np.array(rows).T
    a, b = np.where(y > 0, [p, q], [1 - p, 1 - q])
    # The common root lies within 1e-7 in l1. Each probability has
    # derivative bounded by twice the generator norm, below 3.
    floor = a - 1e-8
    ceiling = np.minimum(1, b + 3.1e-7)
    if np.any(floor <= 0) or np.any(b <= 0):
        raise ValueError("requires smaller numerical slack")
    return dict(
        n=len(rows),
        plus=int((y > 0).sum()),
        ordinary=float(p.sum()),
        rival=float(q.sum()),
        mean_abs_change=float(abs(p - q).mean()),
        log_lr=float(np.log(a / b).sum()),
        lower_log_lr=float(np.log(floor / ceiling).sum()),
    )


def report(path=WINDOWS):
    witness = fit.certificate()
    owners = json.loads(score.SIGNS.read_bytes())
    if owners["forecast"] != digest(score.VIEW / "hashes.json") or owners[
        "proofs"
    ] != digest(score.SIGNS.with_suffix(".npz")):
        raise ValueError("terminal records")
    with np.load(score.SIGNS.with_suffix(".npz")) as z:
        proofs = dict(z)
    result = {}
    total = []
    sites = []
    with np.load(path) as data:
        for key, f in score.read():
            obs = owners["signs"][key]
            np.testing.assert_array_equal(f["homes"], list(map(int, obs)))
            y = np.array(list(obs.values()))
            score.checks(key, f, y, proofs)
            mask = select(f)
            p = probabilities(f, data, key)
            rows = [
                (int(v), float(a), float(b))
                for v, (a, b) in zip(y[mask], p, strict=True)
            ]
            total.extend(rows)
            h = f["homes"]
            at = np.isin(h, fit.B)
            local = [row for ok, row in zip(at[mask], rows, strict=True) if ok]
            sites.extend(local)
            result[key] = dict(
                active=int(f["stop"]),
                owners=len(h),
                reset_at_B=[
                    (int(i), int(u)) for i, u in zip(h[at], f["reset"][at], strict=True)
                ],
                at_B=summarize(local),
                all_eligible=summarize(rows),
            )
    return dict(
        witness=witness["opening_sha256"],
        windows=digest(path),
        runs=result,
        at_B=summarize(sites),
        all_eligible=summarize(total),
    )


if __name__ == "__main__":
    path = WINDOWS
    if len(sys.argv) > 1:
        root, path = map(Path, sys.argv[1:])
        extract(root, path)
    print(json.dumps(report(path), indent=1))
