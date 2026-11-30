"""Follow the enrolled X donor to its first native clear internal neighbor."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import spectator_work_meter as work
from .singleton_x_recoil import stock_vector


def booking():
    lab = work.lab
    owners, words, stocks, digest = work.enrolled()
    capture = json.loads(lab.RECEIPT.read_bytes())["capture"]
    bank1, bank2 = (np.frombuffer(bytes.fromhex(capture[k]), "u1").reshape(2, 33)
                    for k in ("sign1", "sign2"))
    a = lab.PORTS[0]
    assert words[0] == 1 << a and bank1[0, 31] == bank1[1, 31]
    gateway_count = int(bank1[0, 31]).bit_count()
    stocks = lab.turn_gateway(stocks, gateway_count)
    frame = lab.sim.rotation(*lab.PORTS, gateway_count)[3:, 3:] @ lab.first_internal(owners)[2][0, a]
    for seam in reversed(range(len(lab.law.LABELLING))):
        edge = lab.law.LABELLING[seam]
        byte = int(bank2[0, seam])
        count = byte.bit_count()
        turn = lab.sim.rotation(*edge, count)
        if a in edge:
            c, = set(edge) - {a}
            break
        for port in edge:  # Both are clear, since A is the owner's only mark.
            stocks[0, port] = turn[:3, :3].real @ stocks[0, port]
    np.testing.assert_allclose(frame[:, 0], stocks[0, a], atol=1e-14)
    np.testing.assert_allclose(frame.conj().T @ frame, np.eye(3), atol=1e-14)
    record = dict(owner=lab.ROWS[0], source=a, clear_receiver=c, sweep=2,
                  internal_seam=seam, posted_bank_hex=f"{byte:02x}",
                  posted_negatives=count, previous_gateway_negatives=gateway_count,
                  capture_sha256=digest)
    return frame, stocks[0, c], turn, record


def signed_generator(record, turn):
    law = work.lab.law
    g, d = law.cell_seam_terms((record["source"], record["clear_receiver"]))
    k = np.sqrt(min(2., 4. * record["posted_negatives"] / work.lab.sim.SHOTS))
    phase = law.THETA * (1j * k * g + k**2 * d)
    np.testing.assert_allclose(phase, phase.conj().T, atol=1e-14)
    np.testing.assert_allclose(expm(1j * phase), turn, atol=1e-14)
    return np.linalg.eigh(phase[3:, 3:])


def records(wave):
    """Reorder both one-mark paths as (donor orbital, clear orbital)."""
    a, c = wave[3:, :3], wave[:3, 3:].T
    def norm(u):
        return float(np.vdot(u, u).real)
    def rates(phase):
        return [norm((a + sign * phase * c) / np.sqrt(2)) for sign in (1, -1)]
    return c, dict(position=[norm(a), norm(c)], real_sign=rates(1), oriented_sign=rates(-1j))


def serve(wave, turn, service, sign, phase):
    if service == "native":
        output = turn @ wave @ turn.T
    else:
        output = (wave + sign * wave.T) / 2
        if sign == -1:
            output = turn @ output @ turn.T
    output[:, 3:] *= phase
    return output


def compare(frame, clear, turn, basis):
    samples = {}
    weights = abs(basis.conj().T @ frame)**2
    for service in ("native", "retained"):
        for parked, plate in ((False, False), (True, False), (False, True)):
            actual = np.eye(6) if parked else turn
            setting = f"{service}/{'parked' if parked else 'posted'}/{'quarter' if plate else 'open'}"
            samples[setting] = {}
            for sign in ((1,) if service == "native" else (1, -1)):
                operator = np.eye(3) if service == "retained" and sign == 1 else actual[3:, 3:]
                tag_reader = (operator @ frame).conj().T
                transfer = abs(basis.conj().T @ operator @ basis)**2
                np.testing.assert_allclose(transfer, np.eye(3), atol=1e-13)
                def run(mark, occupied):
                    wave = np.outer(stock_vector(mark, occupied), stock_vector(clear, False)).astype(complex)
                    return records(serve(wave, actual, service, sign, 1j if plate else 1))
                c_arrivals = []
                for u in frame.T:
                    c, counters = run(u, True)
                    c_arrivals.append(np.sum(abs(tag_reader @ c)**2, axis=1))
                    aperture = 1. if service == "native" else .5
                    for v in counters.values():
                        np.testing.assert_allclose(sum(v), aperture, atol=1e-13)
                c, counters = run(frame[:, 0], True)
                remote = 0. if service == "native" else .25
                np.testing.assert_allclose(c_arrivals, remote * np.eye(3), atol=1e-13)
                np.testing.assert_allclose(counters["position"], [aperture - remote, remote], atol=1e-13)
                np.testing.assert_allclose(np.sum(abs(basis.conj().T @ c)**2, axis=1),
                                           remote * weights[:, 0], atol=1e-13)
                blank = run(frame[:, 0], False)[1]
                assert sum(blank["position"]) == 0
                # Initial and final generator readings on separate copies with
                # the initial bin selected. Every remote tagged transition is diagonal.
                for k in range(3):
                    resolved = basis.conj().T @ run(basis[:, k], True)[0]
                    np.testing.assert_allclose(np.sum(abs(resolved)**2, axis=1),
                                               remote * np.eye(3)[:, k], atol=1e-13)
                key = "posted" if service == "native" else f"sign_{sign:+}"
                samples[setting][key] = {**counters, "remote_launch_tag_rows_XYZ": c_arrivals,
                    "blank_mark_clicks": blank["position"],
                    "remote_X_generator_bin_probabilities": remote * weights[:, 0]}
    return samples, weights


def clean(x):
    if isinstance(x, dict):
        return {key: clean(v) for key, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return round(float(x), 12)
    return x


def station_counts(samples, weights):
    """Independently sample each launch and analyzer on fresh preparations."""
    starts = 2**16
    stations = {}
    for label, sequence in zip(("A", "B"), np.random.SeedSequence(2020828).spawn(2), strict=True):
        rng = np.random.default_rng(sequence)
        rows = {}
        for setting, branches in samples.items():
            counts = {}
            for launch, name in enumerate("XYZ"):
                tag_rates = sum(np.array(b["remote_launch_tag_rows_XYZ"][launch]) for b in branches.values())
                energy_rates = sum(b["position"][1] for b in branches.values()) * weights[:, launch]
                def reads(rates):
                    probabilities = np.append(rates, max(0., 1 - sum(rates)))
                    return rng.multinomial(starts, probabilities / probabilities.sum()).tolist()
                counts[name] = {"remote_tag_XYZ_then_no_arrival": reads(tag_rates),
                                "remote_generator_low_zero_high_then_no_arrival": reads(energy_rates)}
            for meter in ("real_sign", "oriented_sign"):
                rates = np.array([b[meter] for b in branches.values()])
                counts[meter] = rng.multinomial(starts, rates.flatten() / rates.sum()).reshape(rates.shape).tolist()
            rows[setting] = counts
        stations[label] = rows
    return {"starts_per_independent_menu_and_launch": starts, "seed": 2020828, "reads": stations}


def measure():
    frame, clear, turn, record = booking()
    phases, basis = signed_generator(record, turn)
    samples, weights = compare(frame, clear, turn, basis)
    result = dict(booking=record, marked_generator_phase_radians=phases,
                  generator_bin_probabilities_by_input_XYZ=weights.T,
                  source="Archive replays the native service. Retained and auxiliary readers are controlled repeat preparations.",
                  generator_change="Every supported two-time generator transition is diagonal on the tested service.",
                  measurements=samples, controlled_station_counts=station_counts(samples, weights))
    return clean(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Replace the deposited receipt.")
    args = parser.parse_args()
    path = Path(__file__).with_name("direct-x-arrival.json")
    result = measure()
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(f"Wrote {path.name}")
    elif json.loads(path.read_bytes()) != result:
        raise ValueError("Direct X arrival replay differs from the deposited receipt")
    else:
        print(f"Verified {path.name}")


if __name__ == "__main__":
    main()
