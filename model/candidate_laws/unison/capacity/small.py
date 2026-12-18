"""A complete 20-home conditional instrument, two Fock levels per corner."""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from ...chime import memory
from ...chime_v2 import finite
from .. import reader

HERE = Path(__file__).parent
FILE = HERE / "two_levels.npz"
SEED = 20261218
TRIALS = 64


def source():
    log, raw = reader.read(0)
    J = reader.verify(log, raw)[0]
    edges, area, *_ = memory.chart(log)
    assert len(area) == 12 and np.all(area == 5 / 6)
    return log, raw, J, edges


def circuit(J, edges):
    gates = {
        key: finite._compile(spec)
        for key, spec in [
            ("edge", ("edge", 1 / 6, 1 / 6, 0.0)),
            ("p", ("p", 1 / 3, 1 / 3, 0.0)),
            (-1, ("edge", 0.0, 0.0, -1.0)),
            (1, ("edge", 0.0, 0.0, 1.0)),
        ]
    }
    plan = []
    for flux in J:
        plan.extend((tuple(e), gates["edge"], True) for e in edges)
        plan.extend((tuple(e), gates[j], False) for j, e in zip(flux, edges) if j)
        plan.extend(((i,), gates["p"], True) for i in range(12))
        plan.extend((tuple(e), gates["edge"], True) for e in edges)
    return plan, max(g.error for g in gates.values())


def simulate(plan, rng):
    psi = np.zeros((2,) * 12, complex)
    psi[tuple((rng.random(12) < 1 / 3).astype(int))] = 1
    bins, flags = [], []
    for sites, gate, read in plan:
        psi, b, f = gate.apply(psi, sites, rng.random())
        if read:
            bins.append(b)
        flags.append(f)
    return bins, flags


def acquire():
    log, raw, J, edges = source()
    plan, error = circuit(J, edges)
    rng = np.random.default_rng(SEED)
    bins, flags = (
        np.asarray(v, dtype="u1")
        for v in zip(*(simulate(plan, rng) for _ in range(TRIALS)))
    )
    # Conditional on the recorded comparison sign at each edge, the independent
    # standardized split magnitude remains half-normal. The sign boundary is exact.
    D = np.sign(raw["lo"] - raw["hi"]) * abs(rng.normal(size=(TRIALS, *J.shape)))
    np.savez_compressed(
        FILE,
        bins=bins.reshape(TRIALS, len(J), 72),
        split=np.searchsorted(finite.BOUNDS, D, side="right").astype("u1") - 1,
        flags=flags,
        source=log["records_sha256"],
        seed=SEED,
        gate_error=error,
    )


def audit():
    log, raw, J, edges = source()
    with np.load(FILE, allow_pickle=False) as f:
        if f["source"].item() != log["records_sha256"] or f["seed"].item() != SEED:
            raise ValueError("incorrect preparation")
        bins, flags, split = f["bins"], f["flags"], f["split"]
        assert bins.shape == (TRIALS, len(J), 72)
        assert split.shape == (TRIALS, *J.shape)
        assert (
            flags.shape == (TRIALS, 72 * len(J) + np.count_nonzero(J))
            and flags.max() <= 1
        )
        assert max(bins.max(), split.max()) < len(finite.READOUT)
        assert (np.sign(finite.READOUT[split]) == np.sign(raw["lo"] - raw["hi"])).all()
        error = float(f["gate_error"])
    # First pass rate contrast. With no load impulse this has mean zero.
    B = np.zeros((len(edges), 12))
    B[np.arange(len(edges)), edges[:, 0]] = 1
    B[np.arange(len(edges)), edges[:, 1]] = -1
    B /= np.sqrt(5 / 6)
    K = B.T @ B
    shift = J[0] @ B
    weight = shift / (shift @ shift)
    # Independent ideal calculation, with first half-step fluctuations,
    # measurement imprecision and recoil all included.
    var = 3 + 1.5 * np.diag(K @ K) / 36 + np.diag(K) / 12
    tail = ndtr((shift[None] - finite.BOUNDS[1:-1, None]) / np.sqrt(var))
    binned = (-8.25 + 0.5 * tail.sum(0)) @ weight
    values = finite.READOUT[bins[:, 0, 30:42]] @ weight
    all_flags = flags.sum(1)
    flagged = int((all_flags > 0).sum())
    tails = np.isin(bins, [0, 33]).sum(axis=(1, 2)) + np.isin(split, [0, 33]).sum(
        axis=(1, 2)
    )
    return dict(
        source=log["records_sha256"],
        seed=SEED,
        sha256=hashlib.sha256(FILE.read_bytes()).hexdigest(),
        trials=TRIALS,
        passes=len(J),
        cutoff=2,
        gate_error=error,
        gates_per_trial=flags.shape[1],
        pointers_per_trial=(bins.size + split.size) // TRIALS,
        flagged=flagged,
        reset_count=int(flags.sum()),
        min_resets=int(all_flags.min()),
        max_resets=int(all_flags.max()),
        mean_resets=float(all_flags.mean()),
        tail_bins=int(tails.sum()),
        trials_with_tail=int((tails > 0).sum()),
        signed_rate=dict(
            ideal=1.0,
            ideal_binned=float(binned),
            muted=0.0,
            actual_first_archive=float(raw["rate"][0] @ weight),
            finite=float(values.mean()),
            finite_se=float(values.std(ddof=1) / np.sqrt(TRIALS)),
        ),
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--acquire", action="store_true")
    if parser.parse_args().acquire:
        acquire()
    print(json.dumps(audit(), indent=2, allow_nan=False))
