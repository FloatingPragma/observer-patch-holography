"""Direction and intensity controls for the added two-cell exchange reader."""

import json
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from .inputs import load

TARGET = (5 + sqrt(5)) / 2
EYE = np.eye(12)


def geometry(bonds):
    a = np.zeros((12, 12), int)
    for s, t in bonds:
        a[s, t] = a[t, s] = 1
    assert np.all(a.sum(axis=1) == 5)
    # Each vertex has exactly one other vertex at graph distance three.
    opposite = (a @ a == 0).astype(int)
    assert np.all(opposite.sum(axis=1) == 1)
    assert np.array_equal(a @ a, 3 * EYE - 2 * opposite + 2)
    assert np.array_equal(a + a @ opposite, 1 - EYE - opposite)
    return a, opposite


def compact(ports, opposite):
    # On even amplitudes of zero sum, each opposite pair is one coordinate.
    free = np.ones(12, int)
    free[ports] = 0
    free[opposite[ports].argmax(axis=1)] = 0
    assert free.sum() == 6
    seed = int(np.flatnonzero(free)[0])
    free[[seed, opposite[seed].argmax()]] = -2
    return seed, -free


def apparatus(a, s, t, w):
    base = np.kron(np.eye(2), (5 * EYE - a) / 2)
    b = np.eye(24)[s] - np.eye(24)[12 + t]
    return base + w / 2 * np.outer(b, b)


def exposure(a, s, t, w, launch):
    # Record complex partner amplitudes for twelve exposures. Predict a thirteenth.
    h = apparatus(a, s, t, w)
    u = expm(-1j * h)
    vals = np.linalg.eigvalsh(h)
    lines = vals[np.r_[True, np.diff(vals) > 1e-8]]
    assert (
        len(lines) == 8 and abs(lines[4] - 3) < 1e-12 and abs(lines[6] - TARGET) < 1e-12
    )
    powers = np.exp(-1j * np.arange(1, 14)[:, None] * lines)
    read = np.linalg.pinv(powers[:-1])
    v = np.vstack([launch, np.zeros_like(launch)])
    records = []
    for _ in range(13):
        v = u @ v
        records.append(v[12:])
    trace = np.array(records)
    coeff = np.einsum("ij,jkm->ikm", read, trace[:-1])
    check = np.einsum("ij,jkm->ikm", powers, coeff)
    np.testing.assert_allclose(trace, check, rtol=0, atol=1e-11)
    return coeff[6], coeff[4], trace, abs(read[[6, 4]]).sum(axis=1)


def pair_gap(native):
    f = native["write_thirds"]
    q = native["exchange_change_thirds"]
    g = pi / 4
    h = g * np.array([[1, -1], [-1, 1]]) + np.diag([f * f, (f + q) ** 2]) / 108
    gap = float(np.ptp(np.linalg.eigvalsh(h)))
    assert abs(gap - native["phase_gap_per_count"]) < 1e-11
    u = expm(-1j * h)
    flip = [abs(np.linalg.matrix_power(u, j)[1, 0]) ** 2 for j in range(1, 9)]
    np.testing.assert_allclose(flip, native["flip"], atol=1e-11, rtol=0)
    return gap


def site(row, a, opposite):
    s, t = row["s"], row["t"]
    aux = row["auxiliary"]
    seed, scaled = compact(row["source_ports"], opposite)
    assert seed == aux["preparation_port"] and scaled[s] == 0
    neighbours = np.flatnonzero(a[s])
    assert [sorted([s, j]) for j in neighbours] == aux["bonds"]
    values = scaled[neighbours]
    assert sorted(values) == [-1, -1, 0, 0, 2]
    x = np.tile(scaled[:, None] / sqrt(12), (1, 5))
    for col, j in enumerate(neighbours):
        x[[s, j], col] = x[[j, s], col]
    dark = values == 0
    u = EYE[t]
    odd = (EYE - a / sqrt(5)) @ (EYE - opposite) / 4
    even = (EYE + opposite) / 2 - 1 / 12
    predicted = (1 + 1 / sqrt(5)) * values / (8 * sqrt(12))
    ell = (odd @ u)[:, None] * 4 * predicted
    three = (even @ u)[:, None] * (12 / 5) * values / (4 * sqrt(12))
    readings = []
    for w, key in [(1, "marked_line_abs"), (0.25, "quarter_line_abs")]:
        high, low, trace, gain = exposure(a, s, t, w, x)
        np.testing.assert_allclose(high, ell, rtol=0, atol=1e-11)
        np.testing.assert_allclose(low, three, rtol=0, atol=1e-11)
        np.testing.assert_allclose(abs(high[t]), aux[key], atol=1e-11, rtol=0)
        if w == 1:
            np.testing.assert_allclose(
                abs(trace[0, t]), aux["partner_at_one_abs"], atol=1e-11, rtol=0
            )
        amp = abs(trace[0].sum(axis=0)) / sqrt(12)
        assert np.max(abs(trace[:, :, dark])) < 1e-11
        assert np.max(abs(high.sum(axis=0))) < 1e-11
        assert np.max(abs(high + opposite @ high)) < 1e-11
        assert np.max(abs(low - opposite @ low)) < 1e-11
        power = (abs(high) ** 2).sum(axis=0)
        beat = 2 * (high * low.conj()).real
        assert np.max(abs(beat.sum(axis=0))) < 1e-11
        assert np.max(abs(beat + opposite @ beat)) < 1e-11
        readings.append([*gain, np.min(amp[~dark]), np.max(amp[~dark])])
    record = dict(owners=row["owners"], ports=[s, t], marks=values.tolist())
    return (
        record,
        readings,
        np.column_stack([abs(high[t]), power, beat[t]])[~dark],
        pair_gap(row["native"]),
    )


def read():
    data = load()
    a, opposite = geometry(data["bonds"])
    panels = [site(row, a, opposite) for row in data["scalar"]]
    rows, stats, table, gaps = zip(*panels, strict=True)
    assert (
        len(rows) == len({tuple(r["owners"]) for r in rows}) == 39
        and np.ptp(gaps) < 1e-11
    )
    assert np.max(np.array(stats)[:, :, :2]) < 9
    uniform = np.ones(12) / sqrt(12)
    assert np.max(abs(uniform - opposite @ uniform)) < 1e-11
    return dict(
        source={
            k: data[k]
            for k in ["manifest_sha256", "seed", "run", "shot", "release", "digests"]
        },
        count=sum(len(r["marks"]) for r in rows),
        positive=sum(len(t) for t in table),
        auxiliary_gap=round(TARGET - 3, 12),
        native_gap_per_count=round(gaps[0], 12),
        line_columns=["absolute_port", "total_power", "port_cosine"],
        bright_min_max=np.round(
            np.stack(
                [np.min(np.vstack(table), axis=0), np.max(np.vstack(table), axis=0)]
            ),
            10,
        ).tolist(),
        strengths=[1, 0.25],
        exposure_columns=[
            "max_gain_target",
            "max_gain_three",
            "uniform_at_one_min",
            "uniform_at_one_max",
        ],
        exposure=np.round(
            np.array(
                [
                    [np.max(v[:, 0]), np.max(v[:, 1]), np.min(v[:, 2]), np.max(v[:, 3])]
                    for v in np.array(stats).transpose(1, 0, 2)
                ]
            ),
            10,
        ).tolist(),
        controls=dict(
            uniform_input=round(float(uniform @ uniform), 12),
            checked_below=1e-11,
            tests=[
                "dark_traces",
                "uniform_line_sum",
                "odd_opposite_sum",
                "even_opposite_difference",
                "integrated_cosine",
            ],
        ),
        order="marks are the signed source amplitudes times sqrt(12) by increasing neighbour port",
        rows=list(rows),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
