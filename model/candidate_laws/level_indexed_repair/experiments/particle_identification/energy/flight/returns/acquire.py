"""Drive a fixed radial pickup with ordinary returns and report it on the same bank."""

from functools import cache
import ctypes
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[2]
SOURCE = PARTICLES / "joint/rest_transfer/probe"
probe = runpy.run_path(str(SOURCE / "acquire.py"))
meter = runpy.run_path(str(PARTICLES / "energy/meter.py"))
physical = probe["physical"]
chart = probe["chart"]
CUTS = {"low": 2.5, "high": 3.25}


@cache
def step_phase():
    _, diag, link = meter["original_radial"]()
    off = np.full(len(diag) - 1, link)
    energies, states = eigh_tridiagonal(diag, off, select="i", select_range=(0, 0))
    energy, state = energies[0], states[:, 0]
    image = diag * state
    image[1:] += off * state[:-1]
    image[:-1] += off * state[1:]
    assert np.linalg.norm(image - energy * state) < 1e-10
    return np.exp(4j * energy)


def pickup(tape, slot):
    amplitude = 0j
    impulses = 0
    for code in tape:
        assert 0 <= code < 6
        if code >= 3:
            amplitude *= step_phase()
            if code == slot:
                amplitude += 1
                impulses += 1
    return abs(amplitude) ** 2, impulses


def transmit(bank, ids, t, b, marker, early, roster):
    senders = (t, marker) if early else (marker, t)
    grants = [ids[v] for v in (t, marker) for _ in range(4)]
    trial = physical.reserve(bank, grants)
    physical.advance_reserved(trial, grants, limit=0)
    actions = np.array([ids[v] for v in senders for _ in range(3)], dtype=np.int32)
    view = probe["View"](*(getattr(trial, f).ctypes.data for f in probe["FIELDS"]))
    assert (
        probe["native"]().mounted(
            ctypes.byref(view),
            trial.a.sink,
            trial.a.bea,
            trial.front.shape[1],
            actions.ctypes.data,
            len(actions),
        )
        == 0
    )
    assert trial.credit[ids[b]] == bank.credit[ids[b]] + 2
    entries = {}
    inverse = {k: s for s, k in ids.items()}
    for k in np.flatnonzero((trial.credit + trial.debit) != (bank.credit + bank.debit)):
        site = inverse[k]
        doors = chart(site)
        payers = tuple(inverse[int(p)] for p in trial.priority[k] if p >= 0)
        assert set(payers) == {v for v in doors if not physical.drain(v // 2)}
        assert roster.setdefault(site, [list(doors), list(payers)]) == [
            list(doors),
            list(payers),
        ]
        start = int(bank.credit[k] + bank.debit[k])
        entries[site] = trial.words(k)[start:].tobytes().hex()
    return entries


def acquire(width, fine=False):
    results = {}
    rosters = [{}, {}]

    def observe(key, bank, ids, group, roster):
        _, order, _, _, _ = key.split("/")
        _, u, t, b, *_ = group
        marker = min(v for v in chart(b) if v != t and not physical.drain(v // 2))
        assert t != marker and marker in ids and t in chart(b)
        slot = 3 + list(roster[t][1]).index(u)
        power, hits = pickup(bank.words(ids[t]), slot)
        assert hits in (1, 2)
        # The grant sizes and terminal tasks are fixed for all three comparisons.
        # Only the order of the two reporting bursts is set by the local pickup.
        cuts = {"fine": 17 / 8} if fine else CUTS
        reports = {
            name: transmit(bank, ids, t, b, marker, power > cut, rosters[int(order)])
            for name, cut in cuts.items()
        }
        reports["reset"] = transmit(
            bank, ids, t, b, marker, hits > min(cuts.values()), rosters[int(order)]
        )
        results[key] = dict(
            marker=marker, beforeCredit=int(bank.credit[ids[b]]), reports=reports
        )

    source = probe["run"](width, on_clear=observe)
    original = json.loads(gzip.decompress((SOURCE / "books.json.gz").read_bytes()))
    assert json.loads(json.dumps(source)) == original
    return dict(rosters=rosters, cases=results)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--fine"}:
        raise SystemExit(
            "Use --record to save a missing archive, with assertions enabled."
        )
    fine = "--fine" in sys.argv
    data = acquire(4, fine)
    assert data == acquire(7, fine)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / ("fine.json.gz" if fine else "books.json.gz")
    if "--record" in sys.argv:
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    number = sum(len(row["reports"]) for row in data["cases"].values())
    print(f"Matched {number} reports and the original probe words on both collars.")
