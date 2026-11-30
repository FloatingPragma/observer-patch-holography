"""Mass-blind reader on the exact archived unfiltered one-mark stocks."""
import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from ...observer_metrology.charge.balance import kick_probabilities, ROTOR
from ...row_02.recoil_interference.measure import FORMATION, recovered, sphere

HERE = Path(__file__).resolve().parent
SHOTS = 2**20
SEEDS = (111641, 111647)
BANKS = 16384
CADENCES = ("each", "terminal", "orbital_each")
SIGNS = (1, -1)
UNIT = np.eye(3)
I = np.eye(6)
BIN = np.rint(np.fft.fftfreq(ROTOR)*ROTOR).astype(int)


def draw(rng, weights, n=SHOTS):
    p = np.asarray(weights, float)
    if p.min() < -1e-12 or abs(p.sum() - 1) > 1e-12:
        raise ValueError("Incomplete detector")
    p = np.maximum(p, 0)
    return rng.multinomial(n, p.ravel()/p.sum()).reshape(p.shape)


def sharp(frame, contrast):
    return law.pair_kraus(law.seam_kraus(frame, contrast))


def word_laws(stocks, edge, cadence):
    start = np.kron(*stocks)
    initial = np.outer(start, start.conj())
    pinches = tuple(np.kron(p, q) for p, q in product(law.SECTORS, repeat=2))
    laws = np.zeros((2, 2, 6, 6))
    vectors = {}
    intermediate = np.zeros((2, 2, 3, 3, 6, 6)) if cadence == "orbital_each" else None
    for first, second in product(range(2), repeat=2):
        early, late = [law.seam_unitary(law.cell_seam_terms(edge), index*np.sqrt(2))
                       for index in (first, second)]
        aux = law.channel(sharp(edge, first*np.sqrt(2)), initial)
        if cadence == "each":
            aux = law.channel(pinches, aux)
        if cadence == "orbital_each":
            aux = np.diag(aux.diagonal())
        rho = law.channel(sharp(edge, second*np.sqrt(2)), aux)
        laws[first, second] = rho.diagonal().real.reshape(6, 6)/4
        before = [early @ v for v in stocks]
        if cadence == "orbital_each":
            first_line = [
                (abs(before[0][3:])**2, late[3:, 3:].T),
                (abs(before[1][:3])**2, late[:3, :3].T)]
            expected = np.kron(*[v.T @ np.diag(w) @ v.conj() for w, v in first_line])
            embed = np.kron(I[:, 3:], I[:, :3])
            vectors[first, second] = first_line[0]
            expected = embed @ expected @ embed.T
            source_line, target_line = [w[:, None] * abs(v)**2 for w, v in first_line]
            intermediate[first, second, :, :, 3:, :3] = np.einsum(
                "ij,kl->ikjl", source_line, target_line)/4
            np.testing.assert_allclose(intermediate[first, second].sum(axis=(0, 1)),
                                       laws[first, second], atol=1e-12)
        else:
            psi = tuple(late @ v for v in before)
            pure = np.kron(*psi)
            expected = np.outer(pure, pure.conj())
            vectors[first, second] = np.array([1.]), np.array([psi[0][3:]])
        np.testing.assert_allclose(rho, expected, atol=1e-12, rtol=0)
    return laws, vectors, intermediate


def impulse(rng, charge):
    return {str(polarity): draw(rng, kick_probabilities(0, polarity*charge)).tolist()
            for polarity in SIGNS}


def material_impulse(rng, occupation):
    idle = kick_probabilities(0, 0)
    return {str(sign): draw(rng, (1-occupation)*idle
                            +occupation*kick_probabilities(0, sign)).tolist()
            for sign in SIGNS}


def signed(rng, value, n=SHOTS):
    return int(draw(rng, [(1+value)/2, (1-value)/2], n)[0])


def spin(rng, orbitals):
    rotations = Rotation.from_rotvec([np.pi*UNIT[0], np.pi*UNIT[1],
                                      np.pi*2*UNIT[2], np.pi*4*UNIT[2]]).as_matrix()
    a, b, full, twice = rotations
    for coords in law.port_vectors():
        for transform in (a, b):
            distances = np.linalg.norm(coords[:, None, :] - (coords @ transform.T)[None, :, :], axis=2)
            np.testing.assert_allclose(distances.min(axis=0), 0, atol=1e-12)
    commutator = a @ b @ a.T @ b.T
    out = [float(np.mean([sum(w*np.vdot(v, transform @ v).real
                             for w, v in zip(weights, vectors, strict=True))
                          for weights, vectors in orbitals.values()]))
           for transform in (full, twice, commutator)]
    np.testing.assert_allclose(out, 1, atol=1e-12)
    return [signed(rng, min(x, 1)) for x in out]


def exchange(rng, orbitals, blank, face):
    """Run the three marked/clear transpositions and compare arrived registers."""
    a, b, c = face
    route = [(a, c), (b, a), (c, b)]
    weights = np.array([np.outer(w, w)/4 for w, _ in orbitals.values()])
    starts = draw(rng, weights)
    pending = {}
    for index, (_, vectors) in enumerate(orbitals.values()):
        for first, second in product(range(len(vectors)), repeat=2):
            first_ray = np.r_[np.zeros(3), vectors[first]]
            second_ray = np.r_[np.zeros(3), vectors[second]]
            pending[(index, first, second)] = (
                int(starts[index, first, second]), {a: first_ray, b: second_ray, c: blank},
                {a: I, b: I, c: I})
    stopped = []
    for left, right in route:
        following, refused = {}, {}
        for history, (n, stocks, frames) in pending.items():
            before = np.outer(stocks[left], stocks[right])
            expected = []
            for sign in SIGNS:
                after = (before + sign*before.T)/2
                expected.extend([np.linalg.norm(after[:3, 3:])**2,
                                 np.linalg.norm(after[3:, :3])**2])
            np.testing.assert_allclose(expected, .25, atol=1e-12)
            outcomes = draw(rng, expected, n=n)
            for index in range(2):
                u = law.seam_unitary(law.cell_seam_terms((left, right)), index*np.sqrt(2))
                carried = {**stocks, left: u @ stocks[right], right: u @ stocks[left]}
                turns = {**frames, left: u @ frames[right], right: u @ frames[left]}
                branch = (*history, index)
                following[branch] = (int(outcomes[2*index]), carried, turns)
                refused[branch] = int(outcomes[2*index+1])
        pending = following
        stopped.append(list(refused.values()))
    completed, plus, raw_plus = [], [], []
    for n, stocks, frames in pending.values():
        corrected = [frames[port].T @ stocks[port] for port in (a, b)]
        fringe = float(abs(np.vdot(*corrected))**2)
        np.testing.assert_allclose(fringe, int(np.round(fringe)), atol=1e-12)
        completed.append(n)
        plus.append(signed(rng, min(fringe, 1), n))
        raw_plus.append(signed(rng, min(float(abs(np.vdot(stocks[a], stocks[b]))**2), 1), n))
    assert sum(map(sum, stopped)) + sum(completed) == SHOTS
    return {"launch_word": starts.tolist(), "route_stops": stopped,
            "completed_by_word_and_route_signs": completed,
            "comparison_plus": plus, "comparison_plus_fixed_frame": raw_plus}


def daughter_controls(rng):
    """Prepare a compensated current and each receiving line before the detector."""
    sensitivity = []
    original = np.outer(I[:, 3], I[:, 0])
    for line in range(3):
        turn = I.copy()
        turn[[3, 3+line]] = turn[[3+line, 3]]
        received = original.T @ turn.T
        sensitivity.append(draw(rng, abs(received)**2).tolist())
    return sensitivity


def unblind_sources():
    raw = (sphere.HERE/"formation.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == FORMATION
    output = []
    for level, region in json.loads(gzip.decompress(raw))["levels"].items():
        for archived in region["cells"]:
            if sum(sphere.clock.rest.sphere.first_word(archived)) != 1:
                continue
            port, ring, stocks = recovered(archived)
            assert ring[0] == port
            edge = (port, ring[1])
            face = next(ports for ports in cell().faces() if port in ports and ring[1] in ports)
            route = (*edge, next(x for x in face if x not in edge))
            output.append(([level, archived["cell"], port], edge, route, stocks[:2]))
    assert len(output) == 18
    return output


def decode(registry, standards):
    radius = np.sqrt(np.log(2*BANKS/.01)/(2*SHOTS))
    cap_zero = 1-np.exp(np.log(.01/BANKS)/SHOTS)
    verdict = {}
    for cadence, observations in registry.items():
        q = observations["impulse"]
        readings = []
        for sign in SIGNS:
            key = str(sign)
            lows, zeros, highs = [np.dot(BIN, standards["impulse"][str(v)][key])/SHOTS
                                  for v in (-1, 0, 1)]
            scale = (highs-lows)/2
            readings.append((np.dot(BIN, q[key])/SHOTS - zeros)/abs(scale))
        impulse_ok = all(abs(q-sign) + radius < .1 for q,sign in zip(readings, SIGNS, strict=True))
        spin = np.asarray(observations["turn_plus"])/SHOTS
        spin_ok = all((2*spin-1)*np.array([-1,1,-1])-2*radius > .95)
        comparison = observations["exchange"]
        admitted = sum(comparison["completed_by_word_and_route_signs"])
        negative = admitted - sum(comparison["comparison_plus"])
        rotor_error = np.sqrt(np.log(2*BANKS/.01)/(2*admitted))
        exchange_ok = negative/admitted - rotor_error > .95
        table = np.asarray(observations["daughter_laws"])
        transfer = int(table[:, :, :3, 3:].sum())
        daughter_ok = transfer/SHOTS - radius > .01
        verdict[cadence] = {"charge": bool(impulse_ok), "spin": bool(spin_ok),
                            "exchange": bool(exchange_ok), "daughter": bool(daughter_ok),
                            "transfer": transfer, "admitted_exchange": admitted,
                            "transfer_upper_when_zero": float(cap_zero) if transfer == 0 else None,
                            "nominated": bool(impulse_ok and spin_ok and exchange_ok and daughter_ok)}
    return verdict


def run():
    candidates = unblind_sources()
    rng_key = np.random.default_rng(111613)
    order = rng_key.permutation(len(candidates))
    keys = {}
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        standards = {
            "impulse": {str(q): impulse(rng, q) for q in (-1, 0, 1)},
            "spinor_turn_plus": [signed(rng, sign) for sign in (-1, 1, -1)],
            "pair_comparison_plus": [signed(rng, sign) for sign in (1, -1)],
            "receiver_charge_and_line": daughter_controls(rng),
        }
        cards = {}
        for tag, index in enumerate(order):
            key = f"lot-{tag+1:02d}"
            origin, edge, face, stocks = candidates[index]
            keys[key] = origin
            applicable = {}
            for cadence in CADENCES:
                table, orbitals, intermediate = word_laws(stocks, edge, cadence)
                if cadence == "each":
                    prob = table
                elif cadence == "terminal":
                    np.testing.assert_allclose(table, prob, atol=1e-12, rtol=0)
                source_mark = float(table[:, :, 3:].sum())
                np.testing.assert_allclose(source_mark, 1, atol=1e-12)
                row = {"impulse": material_impulse(rng, min(source_mark, 1)),
                       "turn_plus": spin(rng, orbitals),
                       "exchange": exchange(rng, orbitals, stocks[1], face)}
                if intermediate is None:
                    census = draw(rng, table)
                else:
                    line_bank = draw(rng, intermediate)
                    row["intermediate_and_terminal_laws"] = line_bank.tolist()
                    census = line_bank.sum(axis=(2, 3))
                row["daughter_laws"] = census.tolist()
                applicable[cadence] = row
            cards[key] = {"recorded": applicable, "decoder": decode(applicable, standards)}
        stations.append({"seed": seed, "standards": standards, "blind_cards": cards})
    return {"shots_per_bank": SHOTS, "formation_sha256": FORMATION,
            "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "unblinding_key": keys, "stations": stations}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    path = HERE/"records.json"
    data = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if parser.parse_args().write:
        path.write_text(data)
    elif path.read_text() != data:
        raise SystemExit("Mass-blind records differ")
