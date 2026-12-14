"""A sixth enrolled holder predicts the five-contact work on returning to A."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational

from . import boundary_signals as b
from . import lag_reserve as lag
from . import nested_stress as stress
from . import shared_relays as sr

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
LEFT = 288


def chart():
    row = sr.preparation(4)
    src = sr.source
    meta = json.loads((src.RUNS / "manifest.json").read_bytes())
    path = next(
        u["archive"]
        for u in meta["runs"]
        if u["archive_sha256"] == row["archive_sha256"]
    )
    with np.load(src.RUNS / path) as archive:
        rows = archive["primary_rows"]
        ports, _ = src.native_inputs(archive["neighbors"], archive["reverse"], rows)
    ranks = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    priorities = {(i, j): int(ranks[i, k]) for i, p in enumerate(ports) for k, j in p}
    sites = [LEFT, *row["holders"]]
    graph = sr.nx.Graph(priorities.keys())
    assert sr.nx.is_tree(graph.subgraph(sites))
    assert any(set(e) == {288, 291} for e in sr.nx.bridges(graph))
    assert priorities[288, 291] == priorities[291, 288] == 22
    assert sr.POTENTIAL[4][288] - sr.POTENTIAL[4][291] == 1
    assert LEFT in row["positive"]
    return dict(**row, external=LEFT, extra_priority=22, extra_field=1)


def blocks():
    """Fixed colour multiplicities. Embed the five carriers with 288 in colour 1."""
    words = np.indices((3,) * 6).reshape(6, -1).T
    sums = (words[:, :, None] == np.arange(3)).sum(1)
    axes = np.arange(len(words)).reshape((3,) * 6)
    for counts in np.unique(sums, axis=0):
        ids = np.flatnonzero((sums == counts).all(axis=1))
        sub = ids[ids < 243]
        if len(sub):
            swaps = [
                ids.searchsorted(axes.swapaxes(k, k + 1).ravel()[ids]) for k in range(5)
            ]
            yield sub, swaps


def certificate():
    """Exact linear relationships on rotationally invariant common-plane launches."""
    probes = np.array(b.moments())
    entries = np.zeros((11, 10, 2), dtype=object)
    for ids, swaps in blocks():
        # Use integer scalar products after each exact Gaussian-integer Gram.
        sub = probes[:, ids][:, :, ids].reshape(11, -1)
        h = np.hstack((sub.real, sub.imag)).astype(np.int64).astype(object)
        v = np.eye(len(swaps[0]), len(ids), dtype=complex)
        for j in range(10):
            r = v[: len(ids)]
            g = v.conj().T @ (2 * v - v[swaps[1]] - v[swaps[3]])
            for k, gram in enumerate((r.conj().T @ r, g)):
                assert np.array_equal(gram, gram.round())
                x = np.r_[gram.real.ravel(), gram.imag.ravel()]
                entries[:, j, k] += h @ x.astype(np.int64).astype(object)
            if j < 9:
                for s in [1, 3, 0, 2, 4]:
                    v = v + 1j * v[swaps[s]]

    def col(j, k):
        return Matrix(entries[:, j, k].tolist()) / (2520 * 2 ** (5 * j + k))

    labels = [s for s in lag.SETTINGS if s[1] <= 2]
    base = lag.probes()[:, lag.cols(labels)] / 512
    rows = base.T.nullspace()
    kernel = Matrix.hstack(*rows).T
    responses = Matrix.hstack(*(col(j, 0) for j in range(10)))
    work = Matrix.hstack(*(col(j, 1) - col(0, 1) for j in range(10)))

    def ranks(a):
        return [(kernel * a[:, : j + 1]).rank() for j in range(10)]

    assert ranks(responses) == [0] * 5 + [1] + [2] * 4
    assert ranks(work) == [0] * 3 + [1] + [2] * 6
    # Use two single-holder returns and the same history columns as lag_reserve.
    assert (kernel * responses[:, 7:9]).rank() == 2
    full = base.row_join(responses[:, 7:9])
    select = list(full.rref()[1])
    assert len(select) == 10
    coeff = full[:, select].solve(work[:, 9])
    assert full[:, select] @ coeff == work[:, 9] and select[-2:] == [
        base.cols,
        base.cols + 1,
    ]
    return dict(
        through_lag_two=list(map(list, labels)),
        columns=select,
        coefficients=list(map(str, coeff)),
        return_rank=ranks(responses),
        work_rank=ranks(work),
    )


def propagate(bank):
    """Forward calculation of returns and both active repeats before each A."""
    out = np.zeros((len(bank), 10, 4))
    for ii, ss in blocks():
        y = np.zeros((len(bank), len(ss[0]), len(ss[0])), complex)
        y[:, : len(ii), : len(ii)] = bank[:, ii][:, :, ii]
        p = np.arange(y.shape[1])
        for j in range(10):
            out[:, j, 0] += y[:, p[: len(ii)], p[: len(ii)]].sum(1).real
            for col, k in enumerate((1, 3, 0), 1):
                out[:, j, col] += (y[:, p, p] - y[:, p, ss[k]]).real.sum(1) / 2
            for k in (1, 3, 0, 2, 4):
                z = y + 1j * y[:, ss[k]]
                y = (z - 1j * z[:, :, ss[k]]) / 2
    out[:, :, 1:] = (3 - out[:, :, 1:]) / 4
    return out


def read():
    raw = lag.OUT.read_bytes()
    records = json.loads(raw)
    src = chart()
    assert records["chart"].items() <= src.items()
    cert = certificate()
    coeff = np.array([float(Rational(z)) for z in cert["coefficients"]])
    bank, d = b.lines()
    assert tuple(d) == (15, 24, 15, 24, 15, 15, 24, 15, 24, 21)
    ref, control = [
        np.array(row) / records["scale"] @ bank.reshape(10, -1)
        for row in (records["reference"], records["through_lag"][2]["rival"])
    ]
    ref = ref.reshape(243, 243)
    control = control.reshape(243, 243)
    step = stress.direction() / stress.DEN
    trials = np.array([ref, control, ref - step, ref + step])
    assert all(min(b.weights(x)) > 0 for x in trials)
    rates = propagate(trials)

    # Eighteenth visit of the six holders, probe pair active for the ninth time.
    # The pair's odd sign commutes with that layer.
    odd = 3 - 4 * rates[:, 9, 3]
    exposed = odd + (1 - 3 * odd) * (1 - np.cos(np.pi / 6)) / 6

    def pack(y):
        return np.rint(UNIT * np.array(y)).astype(int).tolist()

    # Fit nothing to these trials. All coefficients are fixed by the gates.
    keys = lag.cols(list(map(tuple, cert["through_lag_two"])))
    history = np.stack([lag.row(y)[keys] for y in trials])
    assert max(abs(history[0] - history[1])) < 1e-9
    assert max(abs(history[2] - history[3])) < 1e-9
    calibration = np.column_stack((history, rates[:, 7:9, 0]))[:, cert["columns"]]
    predicted = calibration @ coeff * np.pi / 2
    work = 2 * np.pi * (rates[:, 0, 1:3] - rates[:, 9, 1:3]).sum(1)
    assert max(abs(work - predicted)) < 1e-10
    return dict(
        chart=src,
        lag_sha256=sha256(raw).hexdigest(),
        scale=UNIT,
        calibration=cert,
        columns=["return_288", "repeat_290", "repeat_483"],
        names=["reference", "rival", "minus", "plus"],
        even_stops=pack(rates[:, :, :3]),
        probe_repeat_idle_then_pulse=pack(
            np.column_stack((rates[:, 9, 3], (3 - exposed) / 4))
        ),
        local_pulse_work=pack(np.pi / 2 * (exposed - odd)),
        predicted_work=pack(predicted),
        net_work=pack(work),
        proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
