"""Independent endpoint and rung checks for the controlled terminal probe."""

import json

import numpy as np

from . import strain_bank as b


def close(x, y, tol=2e-12):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def test_replay_against_receiver_and_pressure():
    data = json.loads(b.OUT.read_bytes())
    assert b.report() == data
    control = json.loads(b.w.OUT.read_bytes())
    for label, trial in data["arms"].items():
        pressure = []
        for hist, reference in zip(trial, control["trials"][label][0], strict=True):
            hist = np.array(hist) / b.UNIT
            slope, half = b.infer(hist)
            pressure.append(slope)
            close(slope, b.w.infer(reference)[0], 4e-10)
            close(half, 4 * reference[2][1] / b.w.UNIT - 1, 2e-10)
            if label == "dephased":
                gain = hist[-1, 0] @ np.arange(10) - 4
                close(gain, [11 / 3600, -11 / 3600], 3e-11)
        close(
            np.mean(pressure),
            dict(dephased=1 / 6, outer=1 / 4, minus=1 / 2, singlet=1)[label],
            4e-10,
        )


def test_energy_sectors_and_actual_final_prices():
    rng = np.random.default_rng(2026120113)
    z = rng.normal(size=(729, 1)) + 1j * rng.normal(size=(729, 1))
    z /= np.linalg.norm(z)
    for origin in b.w.ORIGINS:
        a, _, c = origin

        def price(x):
            return (3 * x - x[:, b.w.W.s.SWAP[a]] - x[:, b.w.W.s.SWAP[c]] - x[::-1]) / 2

        f = np.exp(0.27j)
        x = np.stack([z, f * z]) / np.sqrt(2)
        initial = np.vdot(x, price(x)).real
        for k, piece in enumerate(b.split(x, origin)):
            close(price(piece), k * piece)
        for reverse in (False, True):
            v = b.outputs(z, origin, reverse, 0.37, f)
            ideal = v.sum(axis=(0, 1))
            raw = initial - np.vdot(ideal, price(ideal)).real
            pred = b.bank(v)
            close((7 * pred[0] - 5 * pred[1]) @ np.arange(10) / 2 - 4, raw)
            for row, sign in zip(pred, (1, -1), strict=True):
                # Construct the full outgoing vector by shifting every incoming
                # bank component according to its initial and final prices.
                rho = np.zeros(10)
                final = 0
                for h in (1, 2, 3):
                    out = np.zeros((10, *x.shape), complex)
                    for j in range(4):
                        for k in range(4):
                            out[3 + k - j] += v[j, k] / np.sqrt(2)
                            out[3 + h + k - j] += sign * v[j, k] / np.sqrt(2)
                    rho += (abs(out) ** 2).sum(axis=(1, 2, 3)) / 3
                    final += sum(np.vdot(y, price(y)).real for y in out) / 3
                close(rho, row)
                close(final + rho @ np.arange(10), initial + 4)


def test_unsubtracted_slope_and_no_rung_coherence():
    eps = 1e-5
    for name, z in b.w.relay.launches():
        if name not in ("dephased", "outer"):
            continue
        for reverse in (False, True):

            def rung(s):
                hist = b.bank(b.outputs(z, b.w.ORIGINS[0], reverse, s, 1j))
                return hist @ np.arange(10)

            slope = (rung(eps) - rung(-eps)) / (2 * eps)
            value = 1 / 6 if name == "dephased" else 1 / 4
            close(slope, np.array([value, -value]) / 12, 1e-9)
            # The opposite packet signs mix to the same diagonal bank.
            close(slope.mean(), 0, 1e-9)


def test_shared_record_predicts_raw_rung_differences():
    # No receiver-price or collision reading enters the ladder calculation.
    from ..row_27 import collision_phase as live

    report = json.loads(b.OUT.read_bytes())
    pulses = json.loads(live.OUT.read_bytes())
    assert report["chart"] == pulses["chart"]
    assert pulses["columns_290"][-1] == "pressure"
    answers, ends = {}, {}
    for name in ("sum", "difference", "classical"):
        h = np.array(report["pointers"][name]) / b.UNIT
        close(h.sum(axis=-1), 1, 6e-12)
        assert np.min(h) >= 0
        response = b.slope(h)
        # Erase relative bank phase, retaining every initial price frequency.
        close(response.mean(axis=1), 0, 1e-9)
        answers[name] = response[0, 0] - response[1, 0]
        ends[name] = (h[-1, 0, 0] - h[-1, 1, 0]) @ np.arange(10)
        if name != "classical":
            measured = pulses["at_290"][name]["A"][-1] / pulses["units_per_one"]
            close(6 * answers[name], measured, 1e-8)
    shared = json.loads(b.pointer.OUT.read_bytes())
    trial = next(t for t in shared["trials"] if t["sites"] == [1, 3])

    def zero(name):
        rates = np.array(trial[name]["pointer"]) / shared["denominator"]
        return rates[0, 0] + rates[1, 2] + rates[2, 1]

    contrast = answers["difference"] - answers["sum"]
    close(contrast, 11 / 1752, 3e-9)
    close(contrast, (zero("difference") - zero("sum")) / 8, 3e-9)
    assert -0.000457 < ends["difference"] - ends["sum"] < -0.000456
    close(b.pointer_input(1, False), b.pointer_input(-1, False))
    close(answers["difference"], answers["classical"], 3e-9)
