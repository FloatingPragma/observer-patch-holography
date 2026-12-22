"""Join a ranged charge release to guarded impulse, free phase and work records."""

import argparse
import gzip
from itertools import combinations, permutations, product
import json
from math import pi
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_20.independent_rod import measure as rod
from ..released_energy_receiver import coherent_store as store
from ..released_energy_receiver import control_reset as reset
from ..released_energy_receiver import long_native_work as native

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (230739, 230747)
SHOTS = reset.SHOTS
HOLD = (0, 3, 7)
BINS = np.arange(-2, 3)
SITES = np.arange(5)
P = 2 * pi * BINS / 5
F = np.exp(-1j * np.outer(P, SITES)) / np.sqrt(5)
T = np.roll(np.eye(5), 1, axis=0)
L = 2 * np.eye(5) - T - T.T
H = L / 10
GAPS = np.diag(F @ H @ F.conj().T).real
HARMONIC = np.sin(2 * pi * (SITES - 0.5) / 5)
INITIAL = (0, 0, 1, 1)


def equal(a, b):
    np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)


def ring(ports):
    a, b, c = ports
    edges = set(native.law.LABELLING)
    for tail in permutations(sorted(set(range(12)) - {a, b, c}), 3):
        loop = (b, c, *tail)
        edges_here = {
            tuple(sorted((u, v)))
            for u, v in zip(loop, (*loop[1:], loop[0]), strict=True)
        }
        induced = {tuple(sorted(e)) for e in combinations(loop, 2)} & edges
        if len(induced) == 5 and induced == edges_here:
            return loop
    raise ValueError("No chordless five-port loop through the retained arrival")


def native_flight(loop):
    """Certify each actual edge's pooled position effect on the entire pair."""
    eye = np.eye(36)
    swap = eye.reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    projectors = ((eye + swap) / 2, (eye - swap) / 2)
    mark = np.diag([0, 0, 0, 1, 1, 1])
    q = np.kron(mark, np.eye(6)), np.kron(np.eye(6), mark)
    native_effect = np.zeros((5, 5))
    for i, a in enumerate(loop):
        j = (i + 1) % 5
        edge = tuple(sorted((a, loop[j])))
        turn = native.formation.rotation(*edge, native.SATURATED)
        gates = projectors[0], np.kron(turn, turn) @ projectors[1]
        for observable in q:
            effect = sum(g.conj().T @ observable @ g for g in gates)
            equal(effect, (q[0] + q[1]) / 2)
        booked = np.eye(5)
        booked[i] = booked[j] = (np.eye(5)[i] + np.eye(5)[j]) / 2
        native_effect += booked / 5
    equal(native_effect, np.eye(5) - L / 10)
    return native_effect


def range_ring(loop, rng):
    neighbors = {
        site: sorted(
            set(loop)
            & {b if a == site else a for a, b in native.law.LABELLING if site in (a, b)}
        )
        for site in loop
    }
    rows = []
    for a, b in zip(loop, (*loop[1:], loop[0]), strict=True):
        for start, end in ((a, b), (b, a)):
            echo = rod.echo([start, end], neighbors, rng)
            assert echo["roundtrip_ticks"] == 2 and not echo["wrong"]
            rows.append({"ports": [start, end], "echo": echo})
    cut = rod.echo(list(loop[:2]), neighbors, rng, cut=True)
    assert cut["erasures"] == rod.STARTS
    return {"directed_echoes": rows, "cut": cut}


def ordered_release(amplitude):
    blocks = amplitude[..., reset.ADDRESS]
    failure = (abs(blocks) ** 2).sum(axis=(2, 3))
    wave = np.zeros((*blocks.shape[:2], 5, blocks.shape[-1]), complex)
    wave[..., :2, :] = blocks[..., 1:, :]
    equal(wave[:, :, 1], np.array([1, -1, 1, -1])[:, None, None] * wave[:, :, 0])
    return F @ wave, failure


def probabilities(waves):
    return np.sum(abs(waves) ** 2, axis=-1)


def staged_kick(wave, bins, kick):
    incoming = wave * np.isin(BINS, bins)[:, None]
    factors = np.exp(2j * pi * kick * SITES / 5)
    out = F @ (factors[:, None] * (F.conj().T @ incoming))
    equal(out, np.roll(incoming, kick, axis=-2))
    assert all(-2 <= b + kick <= 2 for b in bins)
    return out


def word_energy(word):
    material, _, first, second = word
    return GAPS[material + 2] + first * GAPS[3] + second * GAPS[4]


def actuator(kick):
    """A finite resonant swap that also returns its debit on the inverse."""
    index = abs(kick)
    terminal = (kick, -kick, int(index != 1), int(index != 2))
    for word in product(BINS.tolist(), BINS.tolist(), (0, 1), (0, 1)):
        changed = {INITIAL: terminal, terminal: INITIAL}.get(word, word)
        equal(word_energy(word), word_energy(changed))
        assert word[0] + word[1] == changed[0] + changed[1]
    return {"before": INITIAL, "moving": terminal, "inverse": INITIAL}


def impulse_laws(wave, weight):
    out = {}
    for kick in BINS.tolist():
        material = staged_kick(wave, (0,), kick)
        rotor = np.exp(-2j * pi * kick * SITES / 5) / np.sqrt(5)
        returned = staged_kick(
            np.exp(-1j * HOLD[-1] * GAPS)[:, None] * material, (kick,), -kick
        )
        rotor_reset = rotor * np.exp(2j * pi * kick * SITES / 5)
        for setting, mode, wave_out, rotor_out in (
            ("moving", kick, material, rotor),
            ("inverse", 0, returned, rotor_reset),
        ):
            pair = probabilities(wave_out)[..., :, None] * abs(F @ rotor_out) ** 2
            accepted = pair.sum(axis=(-2, -1))
            equal(pair[..., mode + 2, 2 - mode], accepted)
            out[kick, setting] = np.concatenate(
                ((weight - accepted)[..., None], pair.reshape(*weight.shape, 25)),
                axis=-1,
            )
    return out


def flights(wave, weight, matrix):
    out = {}
    for kick in (-1, 0, 1):
        moved = staged_kick(wave, (-1, 0, 1), kick)
        position = probabilities(F.conj().T @ moved)
        accepted = position.sum(axis=-1, keepdims=True)
        refusals = weight[..., None] - accepted
        for tick in HOLD:
            phased = np.exp(-1j * tick * GAPS)[:, None] * moved
            arms = {
                "guide": probabilities(F.conj().T @ phased),
                "native": position @ np.linalg.matrix_power(matrix, tick).T,
            }
            if kick:
                differences = GAPS[1 + kick : 4 + kick] - GAPS[1:4]
                assert min(abs(x - y) for x, y in combinations(differences, 2)) > 0.01
                copied = probabilities(phased) @ (abs(F.conj().T) ** 2).T
                equal(copied, np.broadcast_to(accepted / 5, position.shape))
                arms["battery_read"] = copied
            for arm, p in arms.items():
                equal(p.sum(axis=-1, keepdims=True), accepted)
                out[arm, kick, tick] = np.concatenate((refusals, p), axis=-1)
    for tick in HOLD:
        equal(out["native", 1, tick], out["native", -1, tick])
        equal(out["native", 1, tick], out["native", 0, tick])
        equal(
            out["guide", 1, tick][..., 1:],
            out["guide", -1, tick][..., 1:][..., [1, 0, 4, 3, 2]],
        )
    return out


def mass_interval(p, gap):
    lower, upper = p
    lo, hi = gap
    assert lower > 0 and lo > 0
    return [(lower**2 - hi**2) / (2 * hi), (upper**2 - lo**2) / (2 * lo)]


def standards(rng):
    """Keep the clock banks for momentum, the held free line and the battery."""
    spectra = np.diag(F @ T @ F.conj().T)
    equal(np.angle(spectra), -P)
    p_read = {
        k: reset.clock(rng, float(-np.angle(z)))
        for k, z in zip(BINS.tolist(), spectra, strict=True)
    }
    guide = {k: reset.clock(rng, float(GAPS[k + 2])) for k in BINS.tolist()}
    battery = {k: reset.clock(rng, float(GAPS[k + 2])) for k in (1, 2)}
    support_gap = reset.clock(rng, 0.0)
    inferred = {}
    residuals = {}
    for k in (-2, -1, 1, 2):
        p0, p1 = p_read[k]["interval"]
        p = (p0, p1) if k > 0 else (-p1, -p0)
        a, b = guide[k]["interval"]
        rest0, rest1 = guide[0]["interval"]
        gap = (a - rest1, b - rest0)
        c, d = battery[abs(k)]["interval"]
        s0, s1 = support_gap["interval"]
        residual = (gap[0] + s0 - d, gap[1] + s1 - c)
        assert residual[0] < 0 < residual[1]
        residuals[k] = residual
        inferred[k] = mass_interval(p, gap)
    assert max(inferred[k][1] for k in (-1, 1)) < min(inferred[k][0] for k in (-2, 2))
    return {
        "translation": p_read,
        "free_clock": guide,
        "kick_store": battery,
        "support_gap": support_gap,
        "work_balance_intervals": residuals,
        "ordinary_shell_mass_intervals": inferred,
    }


def counted(rng, p, weight):
    law = (p * weight[None, :, None]).clip(0)
    equal(law.sum(), 1)
    return counts(rng, law, SHOTS)


def station(rng, loop, impulses, motion, held, frames, source):
    ranging = range_ring(loop, rng)
    scale = standards(rng)
    banks = {}
    for stop in native.STOPS:
        line = frames[0][3:, 3:]
        stock = held[stop][source]
        population = (line.conj().T @ stock @ line).diagonal().real
        impulses_read = {}
        for (kick, setting), law in impulses.items():
            bank = counted(rng, law, population)
            struck = bank[..., 1:].reshape(4, 3, 5, 5)
            mode = kick if setting == "moving" else 0
            assert struck.sum() == struck[..., mode + 2, 2 - mode].sum() > 0
            impulses_read[f"{kick}/{setting}"] = {
                "counts": native.energy.deposit(bank),
                "admitted": int(struck.sum()),
                "meter_word": actuator(kick)[setting],
            }
        motion_read = {}
        for (arm, kick, tick), law in motion.items():
            bank = counted(rng, law, population)
            # The two launch signs remain in the table. Report the signed
            # first harmonic in the ++ word on the original-start scale.
            mean = float(bank[0, :, 1:].sum(axis=0) @ HARMONIC / SHOTS)
            expectation = float(population @ law[0, :, 1:] @ HARMONIC)
            assert abs(mean - expectation) <= radius(SHOTS, 2)
            motion_read[f"{arm}/{kick}/{tick}"] = {
                "counts": native.energy.deposit(bank),
                "signed_harmonic": mean,
                "computed": expectation,
            }
        for tick in (3, 7):
            off = motion_read[f"guide/1/{tick}"]["signed_harmonic"]
            reflected = motion_read[f"guide/-1/{tick}"]["signed_harmonic"]
            assert min(abs(off), abs(reflected)) > 2 * radius(SHOTS, 2)
            assert off * reflected < 0
        banks[stop] = {"impulses": impulses_read, "motion": motion_read}
    return {"ranging": ranging, "standards": scale, "stops": banks}


def run(center, topology):
    excerpt = native.center_excerpt(center, topology)
    _, held = native.replay_center(excerpt)
    original = json.loads(native.RECEIPT.read_text())
    prior = json.loads(gzip.decompress(reset.RECEIPT.read_bytes()))
    assert original["center_records_sha256"] == excerpt["archive_file_sha256"]
    assert original["topology_sha256"] == excerpt["topology_source_digest"]
    assert prior["source_sha256"][center.name] == digest(center)
    assert prior["words"] == [list(word) for word in reset.WORDS]
    output = []
    for route in original["selected"]:
        loop = ring(route["ports"])
        turns = tuple(
            native.formation.rotation(*edge, native.SATURATED)
            for edge in route["edges"]
        )
        frames = store.spectral_frames(turns)
        wave, weight = ordered_release(reset.release(turns, frames))
        motion = flights(wave, weight, native_flight(loop))
        impulses = impulse_laws(wave, weight)
        stations = [
            station(
                np.random.default_rng([seed, *loop]),
                loop,
                impulses,
                motion,
                held,
                frames,
                route["ports"][0],
            )
            for seed in SEEDS
        ]
        output.append(
            {"launch_ports": route["ports"], "ranged_loop": loop, "stations": stations}
        )
    files = (
        HERE / "DESIGN.md",
        Path(__file__),
        center,
        topology,
        native.RECEIPT,
        reset.RECEIPT,
        Path(reset.__file__),
        Path(rod.__file__),
    )
    return {
        "source_sha256": {p.name: digest(p) for p in files},
        "seeds": SEEDS,
        "original_starts": SHOTS,
        "hold_ticks": HOLD,
        "bins": BINS.tolist(),
        "launch_sign_words": reset.WORDS,
        "motion_layout": ["launch_sign_word", "initial_line", "refusal_then_sites"],
        "impulse_layout": [
            "launch_sign_word",
            "initial_line",
            "refusal_then_material_support",
        ],
        "kick_actuator": {k: actuator(k) for k in BINS.tolist()},
        "pointer_meter": prior["controller"],
        "routes": output,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("center", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = (
        json.dumps(
            run(args.center, args.topology), separators=(",", ":"), allow_nan=False
        )
        + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != body:
        raise ValueError("Ranged release replay differs from its receipt")
    print(
        "Verified ranged motion, signed kicks and the conditional guide work balance."
    )


if __name__ == "__main__":
    main()
