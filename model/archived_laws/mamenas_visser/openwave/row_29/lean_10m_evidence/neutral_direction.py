"""Test whether the enrolled neutral readout can select a vector-stabilizing U(1)."""

import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ...row_22.lean_10m_evidence.collective_readout import recorded_owners
from .shared_polarimeter import booked_words, port_frames, reciprocal


def run():
    center, *peers = recorded_owners()
    address = int(center["owner"])
    banks = booked_words(center)
    readers = np.frombuffer(bytes.fromhex(center["clicks_hex"]), dtype="<u2").reshape(1000, 2)
    sectors = (center["sector_word"] >> np.arange(12)) & 1
    axes = law.port_vectors()[0]
    draw = sim.wide_draws(202)
    source = 3
    selected = next(i for i, edge in enumerate(law.LABELLING) if source in edge and banks[0, i])
    p, q = law.LABELLING[selected]
    sector = slice(3 * sectors[source], 3 * sectors[source] + 3)
    turn = sim.rotation(p, q, int(banks[0, selected]).bit_count())[sector, sector].real
    angle = np.arccos(np.clip((np.trace(turn) - 1) / 2, -1, 1))
    assert 0 < angle < np.pi
    active = []
    peers_before = {}
    external = {}
    for slot, (port, pair) in enumerate(center["gateways"]):
        peer, remote_port, back = reciprocal(center, slot, peers)
        remote = int(peer["owner"])
        key_owner = min(remote, address)
        key_slot = slot if key_owner == address else back
        external[slot] = np.stack([draw(t, sim.EXTERNAL, key_slot, (key_owner,), 8)[0] for t in range(1000)])
        if np.array_equal(axes[pair[0]], -axes[pair[1]]):
            for n in range(9):
                np.testing.assert_allclose(sim.rotation(*pair,n), np.eye(6), atol=1e-14)
            assert sectors[port] == (peer["sector_word"] >> remote_port) % 2
            peers_before[slot] = port_frames(peer, remote_port)[:, :, 0]
        else:
            assert sectors[port] != (peer["sector_word"] >> remote_port) % 2
            active.append(slot)
    assert len(active) == 1 and source in [center["gateways"][s][0] for s in peers_before]
    internal = np.stack([[draw(t, sim.INTERNAL, i, (address,), 8)[0] for i in range(30)]
                         for t in range(1000)])
    terminal = np.stack([draw(t, sim.READER, 0, (address,), 24)[0].reshape(2,12) for t in range(1000)])
    bits = 1 << np.arange(12)
    source_slot = next(s for s, (port, _) in enumerate(center["gateways"]) if port == source)
    def history(orbital_turn_on, scalar):
        stock = np.tile(np.array([1., 0., 0.], dtype=complex), (12,1))
        public = np.zeros_like(banks)
        terminal_words = np.zeros_like(readers)
        for t in range(1000):
            for seam in (range(30) if t%2 == 0 else reversed(range(30))):
                a,b = law.LABELLING[seam]
                overlap = np.vdot(stock[a], stock[b]) if sectors[a] == sectors[b] else 0
                offers = internal[t,seam] < (1 - abs(overlap)**2)/2
                count = int(offers.sum())
                public[t,seam] = np.packbits(offers, bitorder="little")[0]
                transform = sim.rotation(a,b,count).real
                for port in (a,b):
                    start = 3 * sectors[port]
                    block = transform[start:start+3,start:start+3]
                    if (t,seam,port) == (0,selected,source):
                        if orbital_turn_on:
                            stock[port] = block @ stock[port]
                        stock[port] *= np.exp(-1j * scalar * angle)
                    else:
                        stock[port] = block @ stock[port]
            for slot, (port, pair) in enumerate(center["gateways"]):
                gap = 0 if slot in active else np.vdot(stock[port], peers_before[slot][t])
                offers = external[slot][t] < (1 - abs(gap)**2)/2
                public[t,30+slot] = np.packbits(offers, bitorder="little")[0]
                start = 3 * sectors[port]
                stock[port] = sim.rotation(*pair,int(offers.sum())).real[start:start+3,start:start+3] @ stock[port]
            terminal_words[t] = (terminal[t] < 1-abs(stock[:,0])**2) @ bits
        return public, terminal_words

    controls = []
    baseline = None
    for orbital_on in (True, False):
        for b in (0, 1, -1):
            observed, clicks = history(orbital_on,b)
            if orbital_on:
                np.testing.assert_array_equal(observed, banks)
                np.testing.assert_array_equal(clicks, readers)
            if b == 0:
                baseline = (observed,clicks)
            else:
                np.testing.assert_array_equal(observed, baseline[0])
                np.testing.assert_array_equal(clicks,baseline[1])
            changes = sum(int(v).bit_count() for v in observed[:,30+source_slot]^banks[:,30+source_slot])
            controls.append({"orbital_turn_on":orbital_on,"trial_scalar_coefficient":b,
                             "source_gateway_changed_bits_vs_original":changes})
        assert orbital_on or changes > 0

    # A supplied path-coherent comparison with the native turn's -1 eigenline
    # distinguishes vector from ray invariance. It is absent from the archive.
    vals,vecs=np.linalg.eig(turn)
    vacuum = vecs[:,int(np.argmax(vals.imag))]
    amplitude = np.vdot(vacuum,turn @ vacuum)
    np.testing.assert_allclose(amplitude,np.exp(1j*angle),atol=1e-13)
    probes = [float((1+(np.exp(-1j*b*angle)*amplitude).imag)/2) for b in (0,1,-1)]
    shots=2**18
    counts=[np.random.default_rng(seed).binomial(shots,probes).tolist() for seed in (68117,68119)]
    error=sqrt(log(12/.01)/(2*shots))
    for station in counts:
        assert (station[0]-station[1])/shots > 2*error
        assert (station[2]-station[0])/shots > 2*error
    return {"row":center["reported_row"],"port":source,"first_active_seam":list(law.LABELLING[selected]),
            "original_bank_byte":int(banks[0,selected]),"angle_radians":float(angle),
            "original_booking_bytes_per_scalar_setting":banks.size,
            "original_terminal_bits_per_scalar_setting":readers.size*12,
            "controlled_real_turn_and_scalar":controls,"coherent_reference_b_order":[0,1,-1],
            "coherent_reference_predicted_sine_rates":probes,"coherent_reference_click_counts":counts,
            "shots_per_station_input":shots,"simultaneous_99_probability_error":error}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))

