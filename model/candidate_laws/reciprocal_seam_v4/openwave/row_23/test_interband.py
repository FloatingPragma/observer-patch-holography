"""Independent predictions from the two earlier clocks and a direct cancellation control."""

import json

import numpy as np

from . import interband as r

DATA = json.loads(r.OUT.read_bytes())


def close(x, y, tol):
    np.testing.assert_allclose(x, y, rtol=0, atol=tol)


def rates(w):
    return np.array(w) / r.UNIT


def test_replay():
    actual = r.report()
    assert [list(pair) for pair in actual["plates"]] == DATA["plates"]
    assert (
        list(actual["bins"]) == DATA["bins"]
        and list(actual["travel"]) == DATA["travel"]
    )
    assert list(actual["stops"]) == DATA["stops"]
    assert actual["scale"] == DATA["scale"] and actual["delays"] == DATA["delays"]
    close(actual["angle"], DATA["angle"], 1)
    for a, b in zip(actual["rows"], DATA["rows"], strict=True):
        assert a["field"] == b["field"]
        for key in b:
            close(a[key], b[key], 3)


def spectrum(rows):
    a, b, c, d = rates(rows).transpose(1, 2, 0)
    return (a - b - 1j * (c - d)) / 2


def test_two_clocks_predict_the_first_response_and_moving_line():
    # Only the separate clock and electric-hold calibrations enter the forecast.
    theta = rates(DATA["angle"]).mean()
    assert abs(theta - 1 / 36) < 2e-9
    t = np.arange(1, r.N + 1)
    for row in DATA["rows"]:
        omega = rates(row["addition"]) + rates(row["withdrawal"])
        assert np.ptp(omega) < 6.4e-9
        m = omega.mean() / 2
        e = rates(row["motion"]).mean()
        assert abs(np.cos(e) + np.cos(m) / 2) < 1e-10
        assert 2 * m < 2 * np.pi - 2 * e < np.pi
        for gap, nearest in (
            (omega, 7 if row["field"] == 0 else 2),
            (2 * np.pi - 2 * rates(row["motion"]), 171),
        ):
            assert np.all(np.rint(gap * r.N / (2 * np.pi)) == nearest)

        def predict(p):
            return (np.sin(m) / np.sin(p)) ** 2 * np.sin(2 * theta) * np.sin(2 * t * p)

        pooled = (predict(m) + 2 * predict(e)) / 3
        for tag, bins, p in (("scans", r.BINS, m), ("moving", r.TRAVEL, e)):
            sheets = spectrum(row[tag])
            dft = np.exp(-2j * np.pi * np.outer(bins, t) / r.N) / r.N
            observed = sheets[0] - sheets[1]
            close(observed, dft @ pooled, 1e-7)
            close(sheets[2] - sheets[3], dft @ predict(p), 1e-7)
            if tag == "scans":
                assert bins[np.argmax(abs(observed))] == round(
                    2 * m * r.N / (2 * np.pi)
                )
            else:
                assert bins[np.argmax(abs(sheets[2] - sheets[3]))] == 171


def test_reciprocal_plate_removes_flight_and_exposes_drift():
    for row in DATA["rows"]:
        omega = rates(row["addition"]) + rates(row["withdrawal"])
        for tag, angle, hit in zip(
            ("scans", "moving"),
            (omega, 2 * rates(row["motion"])),
            rates(row["single"]),
            strict=True,
        ):
            z = spectrum(row[tag])
            denominator = 2 * (1 - hit) * np.sin(angle.mean()) * (z[2] - z[3])
            assert min(abs(denominator)) > 2.5e-6
            assert max(abs(z[2] - z[3])) < 0.026
            # Hold both reciprocal-pulse bins until the earlier clock, single
            # transition probability, route meter and plate dial have predicted them.
            close(z[4] - z[5], np.tan(rates(DATA["angle"]).mean()) * denominator, 2e-11)
            price = np.arctan((z[4] - z[5]) / denominator) / 3
            close(price, 1 / 108, 7e-8)
            drift = np.arctan((z[6] - z[7]) / denominator) / 3
            assert np.ptp(drift.real) > 0.01
    # At 1e-10 per rate, the complex numerator costs 2 sqrt(2) eps.
    eps = 1e-10
    delta = 2 * ((eps + 3.2e-9) * 0.026 + 2 * np.sqrt(2) * eps)
    assert (2 * np.sqrt(2) * eps + 0.03 * delta) / (2.5e-6 - delta) < 0.00013


def test_even_array_and_resolved_transfers():
    for row in DATA["rows"]:
        m = (rates(row["addition"]) + rates(row["withdrawal"])).mean() / 2
        close(rates(row["six"]), 0.5, 2e-12)
        pair = rates(row["opposite"])
        close(pair[:, 0], pair[:, 1], 1e-12)
        close(
            pair[:, 0], np.sin(1 / 18) ** 2 * np.sin(m * np.array(r.TIMES)) ** 2, 1e-8
        )
        assert max(pair[:, 0]) > 0.0025
        # A sequence of distinct, site-dependent impulse choices with local readers.
        size = 6
        k = 2 * np.pi * np.arange(size) / size
        x, _ = r.visit.prepare(row["field"])
        wave = np.exp(1j * np.outer(np.arange(size), k)) / np.sqrt(size)
        live = np.column_stack(
            [
                np.kron(wave[:, j], np.kron(r.negative_spin(p, m), x))
                for j, p in enumerate(k)
            ]
        )
        step = r.visit.advance(row["field"], size=size)
        plate = r.clocks.electric()
        mix = np.kron(np.eye(size), np.kron(r.visit.neutral(1), r.cable.I))
        for n in range(7):
            routes = np.vstack(
                [
                    np.linalg.matrix_power(plate, (n + j * j) % 3 - 1).diagonal()
                    for j in range(size)
                ]
            )
            live = (
                step
                @ mix.conj().T
                @ (np.repeat(routes, 2).reshape(-1, 1) * (mix @ live))
            )
            local = live.reshape(size, 2, 2, size)
            close(
                np.einsum("ijak,ilak->ijl", local, local.conj()),
                np.tile(np.eye(2) / 2, (size, 1, 1)),
                1e-11,
            )


def test_one_uncalibrated_ratio_predicts_two_held_changes():
    # Check both writes independently of the dial arithmetic, including its common term.
    for pair in r.FIELDS:
        f = np.array(pair)
        nominal = np.diag(np.exp(-1j * ((f + 3) ** 2 - f**2) / 108))
        close(r.dial(pair), nominal, 1e-14)
        if pair != r.FIELDS[-1]:
            close(r.dial(pair, changed=True), nominal, 1e-14)
    close(r.dial(r.FIELDS[0]), r.clocks.electric(), 1e-14)

    # Only field 0 at rest and delay 17, two plate settings. Apply a fixed
    # unknown affine response to the data. No frequency, phase or mass calibration.
    train = 0.1 + 0.7 * rates(DATA["rows"][0]["stronger"])[:2, :2, 0]
    one, two = train[:, 0] - train[:, 1]
    assert one > 0.027
    value = two / one
    odd = value**4 - 3 * value**2 + 1
    even = (value**2 + value - 1) ** 2
    close([odd, even], [4.93848719, 24.84605164], 1e-8)
    for row in DATA["rows"]:
        data = rates(row["stronger"])
        # New detector gains, common to all plate settings on each comparison.
        a = 0.125 + data[:, 2:4] * [0.6, 0.5]
        c = 0.25 + data[:, 4:] * [0.5, 0.625]
        signs = a[:, 0] - a[:, 1]
        hits = (c[:, 0] + c[:, 1]) / 2 - c[:, 2]
        assert min(abs(signs[0])) > 6e-6
        assert min(abs(hits[0])) > 9.7e-8
        close(signs[2] / signs[0], odd, 4e-7)
        close(hits[2] / hits[0], even, 6e-5)
        assert min(abs(signs[3] / signs[0] - odd)) > 0.31
        assert min(abs(hits[3] / hits[0] - even)) > 3.39
