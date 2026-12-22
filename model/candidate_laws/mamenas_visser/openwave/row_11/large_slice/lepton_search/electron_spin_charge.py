"""Read Coulomb charge and exchange/angular sectors on the enrolled X gateway."""

import argparse
import json
from pathlib import Path

import numpy as np

from ....row_08.particle_hole import attachment
from ....row_20.experiment import clock, observe, service
from . import spectator_work_meter as work

lab = work.lab
RESULT = Path(__file__).with_name("electron_spin_charge.json")


def charge_readout(v):
    # Use the same calibrated native clock, traced SWAP effects and gain as OW-08.
    effect = []
    io = np.eye(6)
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    minus = ((np.eye(36) - swap)/2).reshape(6, 6, 6, 6)
    for sector in (0, 1):
        effect.append(sum(np.einsum("abij,b,j->ai", minus, ref.conj(), ref)
                          for ref in io[3*sector:3*sector+3])/3)
    edge = attachment.EDGES[0]
    ready, meters = clock(edge, 0)
    idle, active = [float(observe(meters, lab.law.channel(service(edge, s), ready))[0][1])
                    for s in (0, 1)]
    gain = active-idle
    decoded = io/2 + 3*((idle*io + gain*effect[0]) - (idle*io + gain*effect[1]))/gain
    np.testing.assert_allclose(decoded, lab.law.SECTORS[1], atol=2e-13)
    source = np.r_[np.zeros(3), v]
    blank = io[0]
    def dark(stock):
        return np.array([np.vdot(stock, (idle*io+gain*e)@stock).real for e in effect])
    u, b = dark(source), dark(blank)
    value = 3*((u[0]-u[1]) - (b[0]-b[1]))/gain
    np.testing.assert_allclose(value, 1, atol=2e-13)
    return {"calibration_edge": list(edge), "clock_gain": round(gain, 10),
            "dark_probabilities_original_mark": np.round(u, 10).tolist(),
            "dark_probabilities_fresh_clear_reference": np.round(b, 10).tolist(),
            "source_minus_clear_reference_coulomb_units": round(value, 10),
            "scope": "Calibrated finite Coulomb-source family. On the original marked peer the excess relative to that peer's marked inventory is zero. No SI conversion."}


def spin_sectors():
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    odd = (np.eye(9)-swap)/2
    scalar = np.eye(3).ravel()/np.sqrt(3)
    j0 = np.outer(scalar, scalar)
    j2 = (np.eye(9)+swap)/2-j0
    J = [1j * lab.law.hat(axis) for axis in np.eye(3)]
    pair = [np.kron(j, np.eye(3)) + np.kron(np.eye(3), j) for j in J]
    np.testing.assert_allclose(sum(j@j for j in J), 2*np.eye(3), atol=2e-13)
    np.testing.assert_allclose(sum(j@j for j in pair), 2*odd+6*j2, atol=2e-13)
    return swap, np.array([j0, odd, j2])


def run():
    owners, words, first_stocks, digest = work.enrolled()
    capture = json.loads(lab.RECEIPT.read_bytes())["capture"]
    tag = (words[:, None] >> np.arange(12)) & 1
    ports = lab.PORTS
    assert tag[0, ports[0]] == tag[1, ports[1]] == 1
    stocks = np.zeros((2, 12, 3))
    stocks[:, :, 0] = 1
    native = np.array([[lab.sim.rotation(*edge, n).real for n in range(9)] for edge in lab.law.LABELLING])
    gateway = np.array([lab.sim.rotation(*ports, n)[3:, 3:].real for n in range(9)])
    swap, sectors = spin_sectors()
    expectation = []
    minus_count = 0
    epochs = []
    clocks = None
    for t in range(1000):
        internal = np.zeros((2, 30), np.uint8)
        archived = (np.frombuffer(bytes.fromhex(capture[f"sign{t+1}"]), dtype=np.uint8).reshape(2, 33)
                    if t+1 in (1, 2, 1000) else None)
        for edge in (range(30) if t % 2 == 0 else range(29, -1, -1)):
            a, b = lab.law.LABELLING[edge]
            dot = np.einsum("ij,ij->i", stocks[:, a], stocks[:, b])
            minus = np.clip((1-(tag[:, a]==tag[:, b])*dot**2)/2, 0, 1)
            signs = lab.DRAW(t, lab.sim.INTERNAL, edge, owners, 8) < minus[:, None]
            internal[:, edge] = np.packbits(signs, axis=1, bitorder="little")[:, 0]
            for idx, count in enumerate(signs.sum(axis=1)):
                for p in (a,b):
                    k = 3*tag[idx, p]
                    stocks[idx,p] = native[edge,count,k:k+3,k:k+3] @ stocks[idx,p]
        if archived is not None:
            np.testing.assert_array_equal(internal, archived[:, :30])
        u, v = stocks[0, ports[0]], stocks[1, ports[1]]
        if t == 0:
            np.testing.assert_allclose(stocks, first_stocks, atol=2e-13)
            clocks = charge_readout(u)
        joint = np.kron(u,v)
        weights = np.einsum("i,qij,j->q", joint, sectors, joint)
        contrast = float(joint @ swap @ joint)
        np.testing.assert_allclose(contrast, (u @ v)**2, atol=1e-12)
        np.testing.assert_allclose(weights, [contrast/3,(1-contrast)/2,1-contrast/3-(1-contrast)/2], atol=1e-11)
        expectation.append(contrast)
        draws = lab.DRAW(t, lab.sim.EXTERNAL, 1, (owners[0],), 8)[0]
        negative = draws < weights[1]
        count = int(negative.sum())
        minus_count += count
        byte = int(np.packbits(negative, bitorder="little")[0])
        if archived is not None:
            assert archived[0,31] == archived[1,31] == byte
            epochs.append({"sweep": t+1, "recorded_shared_byte": byte, "original_minus_signs": count,
                           "exchange_expectation": round(contrast,9),
                           "calculated_internal_pair_spin_0_1_2_weights": np.round(weights,9).tolist()})
        for i, p in enumerate(ports):
            stocks[i,p] = gateway[count] @ stocks[i,p]
        if t+1 in (1, 2, 213, 245, 1000):
            recorded = np.frombuffer(bytes.fromhex(capture[f"click{t+1}"]), "<u2").reshape(2,2)
            ur = lab.DRAW(t, lab.sim.READER, 0, owners, 24).reshape(2,2,12)
            np.testing.assert_array_equal((ur < (1-stocks[:,None,:,0]**2)) @ (1<<np.arange(12)), recorded)
    return {
        "source_row_port": [lab.ROWS[0],ports[0]], "peer_row_port": [lab.ROWS[1],ports[1]],
        "capture_sha256": digest, "original_internal_booking_bytes_verified": 2*30*3,
        "original_shared_exchange_bytes_verified": 3, "original_detector_bits_verified": 2*2*12*5,
        "coulomb_clock_on_X": clocks, "recorded_epochs": epochs,
        "replayed_gateway_signs": 8000, "replayed_minus": minus_count,
        "exchange_expectation_min_mean_max": np.round([min(expectation),np.mean(expectation),max(expectation)],9).tolist(),
        "odd_herald_internal_j": 1, "single_triplet_internal_casimir_J2": 2,
        "two_identical_independent_X_preparations_exchange_expectation": 1,
        "scope": "Original X launch, independently prepared sharp marked source and peer. The internal angular chart labels the antisymmetric correlation of two marks. Physical field spin, statistics of whole identified carriers and signed electron vs positron calibration require separate source premises."
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    elif json.loads(RESULT.read_bytes()) != result:
        raise ValueError("Electron charge/exchange replay differs from receipt")
    print(json.dumps(result, indent=2))
