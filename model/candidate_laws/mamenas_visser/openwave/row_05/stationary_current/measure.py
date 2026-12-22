"""Finite posted-tape acquisition for the fourth-port polarimeter."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_spin import (
    __main__ as charged,
)
from model.candidate_laws.mamenas_visser.openwave.row_05.face_current import (
    measure as face,
)
from model.executable_model import cell


HERE = Path(__file__).resolve().parent
HANDS = (0, 1, -1)
SPIN = np.arange(-1, 2)
TRIALS = 2**23
SEEDS = (805411, 805439)
ALPHA = 0.01
LOOKS = 4096
STOP = {
    "boundary": (0, 1, 2, 3, 5, 7, 10, 12),
    "internal": (1, 5, 12),
    "parked": (1, 5, 12),
    "erased": (2, 12),
    "host": (2, 12),
}


def patch():
    board = cell()
    first = sorted(board.faces())[0]
    next_face = min(f for f in board.faces() if len(set(f) & set(first)) == 2)
    source = face.oriented(first)
    (probe,) = set(next_face) - set(first)
    inside = tuple(zip(source, source[1:] + source[:1], strict=True))
    boundary = tuple((x, probe) for x in sorted(first) if probe in board.neighbours[x])
    return source, probe, inside, boundary


def instruments():
    tag, accepted, circular, clocks = charged.source()
    axial = np.real(1j * np.cross(circular, circular.conj()))
    axial /= np.linalg.norm(axial)
    source, probe, inside, boundary = patch()
    sites = (*source, probe)
    face_normal = law.port_vectors()[0][list(source)].sum(axis=0)
    face_normal /= np.linalg.norm(face_normal)
    values, analyzer = np.linalg.eigh(1j * law.hat(face_normal))
    np.testing.assert_allclose(values, SPIN, rtol=0, atol=1e-12)
    native, parked = {}, {}
    ident = np.eye(81)
    for edge in (*inside, *boundary):
        a, b = (sites.index(p) for p in edge)
        plus_turn = law.seam_kraus(edge, 0.0)[0][:3, :3]
        np.testing.assert_allclose(plus_turn, np.eye(3), rtol=0, atol=1e-13)
        local = law.seam_kraus(edge, np.sqrt(2.0))[0][:3, :3]
        np.testing.assert_allclose(local.imag, 0, rtol=0, atol=1e-13)
        turn = face.tensor([local.real if i in (a, b) else np.eye(3) for i in range(4)])
        swap = ident.reshape(3, 3, 3, 3, 81).swapaxes(a, b).reshape(81, 81)
        plus, minus = (ident + swap) / 2, (ident - swap) / 2
        native[edge] = (plus, turn @ minus)
        parked[edge] = (plus, minus)
        for ks in (native[edge], parked[edge]):
            np.testing.assert_allclose(
                sum(k.T @ k for k in ks), ident, rtol=0, atol=3e-13
            )
            np.testing.assert_allclose(
                sum(k @ k.T for k in ks), ident, rtol=0, atol=3e-13
            )
    return {
        "tag": tag,
        "accept": accepted,
        "circular": circular,
        "axial": axial,
        "clocks": clocks,
        "source": source,
        "probe": probe,
        "inside": inside,
        "boundary": boundary,
        "analyzer": analyzer,
        "normal": face_normal,
        "native": native,
        "parked": parked,
        "cycle": face.circulation_projectors(),
    }


def components(data, arm, hand):
    """One incoherent preparation component, with its calibrated source return ray."""
    host = data["axial"]
    for c in (data["circular"], data["circular"].conj()):
        located = [
            face.tensor([c if i == j else host for i in range(3)]) for j in range(3)
        ]
        target = sum(
            face.OMEGA ** (-hand * j) * state for j, state in enumerate(located)
        ) / np.sqrt(3)
        if arm == "host":
            states = [face.tensor([host] * 3)]
        elif arm == "erased":
            states = located
        else:
            states = [target]
        for ray in states:
            yield 0.5 / len(states), target, np.kron(ray, host)


def readout(vectors, wanted, data):
    # Each row is an unnormalized amplitude for its public word.
    frame = vectors.reshape(-1, 27, 3)
    polar = frame @ data["analyzer"].conj()
    remote = np.sum(abs(polar) ** 2, axis=1)
    hit = abs(np.einsum("i,wik->wk", wanted.conj(), polar)) ** 2
    joint = np.maximum(np.stack((hit, remote - hit), axis=1), 0)
    cycle = np.stack(
        [np.sum(abs(effect @ frame) ** 2, axis=(1, 2)) for effect in data["cycle"]],
        axis=1,
    )
    return joint, cycle


def weights(data, arm, stops):
    outside = data["boundary"]
    inside = data["inside"]
    calendar = inside + outside if arm == "internal" else outside + inside
    kraus = data["parked" if arm == "parked" else "native"]
    joint = {t: np.zeros((3, 2**t, 2, 3)) for t in stops}
    cycle = {t: np.zeros((3, 2**t, 3)) for t in stops}
    for index, hand in enumerate(HANDS):
        for weight, wanted, vector in components(data, arm, hand):
            vectors = vector[None]
            for t in range(max(stops) + 1):
                if t in joint:
                    j, c = readout(vectors, wanted, data)
                    joint[t][index] += weight * j
                    cycle[t][index] += weight * c
                if t < max(stops):
                    branches = [
                        vectors @ k.T for k in kraus[calendar[t % len(calendar)]]
                    ]
                    vectors = np.stack(branches, axis=1).reshape(-1, 81)
    for t in stops:
        np.testing.assert_allclose(
            joint[t].sum(axis=(2, 3)), cycle[t].sum(axis=2), atol=2e-13, rtol=0
        )
        np.testing.assert_allclose(cycle[t].sum(axis=(1, 2)), 1, atol=2e-12, rtol=0)
        np.testing.assert_allclose(
            cycle[t][1].sum(axis=1), cycle[t][2].sum(axis=1), atol=2e-13, rtol=0
        )
    return joint, cycle


def draw(rng, probabilities, shots=TRIALS):
    weights = np.maximum(0, np.array(probabilities).ravel()).round(14)
    if abs(weights.sum() - 1) > 2e-10:
        raise ArithmeticError("non-unit total probability")
    return rng.multinomial(shots, weights / weights.sum()).tolist()


def signed_summary(joint, cycle, decoder):
    results = []
    for i in (1, 2):
        j = joint[i]
        total = j.sum()
        spin = j @ SPIN
        returned = j[:, 0].sum()
        results.append(
            {
                "remote": spin.sum() / total,
                "remote_reading_word": np.sum(decoder * spin.sum(axis=1)) / total,
                "strict_return_probability": returned / total,
                "remote_on_return": spin[:, 0].sum() / returned
                if returned / total > 1e-12
                else None,
                "source": cycle[i].sum(axis=0) @ HANDS / cycle[i].sum(),
            }
        )
    return {
        key: float(results[0][key] - results[1][key])
        if results[0][key] is not None and results[1][key] is not None
        else None
        for key in results[0]
        if key != "strict_return_probability"
    } | {
        "strict_return_probability": [
            float(item["strict_return_probability"]) for item in results
        ]
    }


def acquire_words(data, rngs, raw):
    runs, codec = {}, {}
    for arm, stops in STOP.items():
        joint, cycle = weights(data, arm, stops)
        for t in stops:
            name = f"{arm}/{t}"
            distribution = joint[t]
            signed = distribution[1].sum(axis=1) @ SPIN
            decoder = np.where(signed < -1e-13, -1, 1)
            codec[name] = "".join("-" if x < 0 else "+" for x in decoder)
            plain = distribution[1].sum(axis=(1, 2)) - distribution[2].sum(axis=(1, 2))
            np.testing.assert_allclose(plain, 0, rtol=0, atol=2e-13)
            result = {
                "terminal": signed_summary(distribution, cycle[t], decoder),
                "max_word_probability_difference": np.max(abs(plain)),
                "stations": [],
            }
            for station, rng in enumerate(rngs):
                banks = []
                for meter, table in (("joint", distribution), ("face", cycle[t])):
                    record = draw(
                        rng,
                        np.r_[1 - data["accept"], data["accept"] * table.ravel() / 3],
                    )
                    raw[f"{name}/{station}/{meter}"] = record
                    banks.append(np.array(record[1:]).reshape(table.shape))
                result["stations"].append(signed_summary(*banks, decoder))
            runs[name] = result
    return runs, codec


def vector_purity(data, arm, hand):
    return sum(
        weight * np.outer(ket, ket.conj())
        for weight, _, ket in components(data, arm, hand)
    )


def step(rho, operators):
    return sum(k @ rho @ k.T for k in operators)


def long_tape(data, rngs, raw):
    calendar = data["boundary"] + data["inside"]
    js = np.kron(data["cycle"][1] - data["cycle"][2], np.eye(3))
    jr = np.kron(
        np.eye(27), data["analyzer"] @ np.diag(SPIN) @ data["analyzer"].conj().T
    )
    probe_norm = np.vdot(js, js).real
    np.testing.assert_allclose(probe_norm, 48, rtol=0, atol=2e-12)
    output = {}
    stops = {2, 7, 12, 42, 162, 642}
    for hand in (1, -1):
        rho = vector_purity(data, "boundary", hand)
        initial = np.vdot(rho, rho).real
        current_squares = 0.0
        sharp_losses = 0.0
        for t in range(643):
            edge = calendar[t % len(calendar)]
            pre_purity = np.vdot(rho, rho).real
            source = np.vdot(js, rho).real
            remote = np.vdot(jr, rho).real
            after = step(rho, data["native"][edge])
            post_purity = np.vdot(after, after).real
            loss = pre_purity - post_purity
            if loss < -1e-13:
                raise ArithmeticError("a native step increased purity")
            if edge in data["inside"]:
                plus, _ = data["native"][edge]
                swap = 2 * plus - np.eye(81)
                comm = rho @ swap - swap @ rho
                np.testing.assert_allclose(
                    loss, np.vdot(comm, comm).real / 4, rtol=0, atol=2e-12
                )
                if source**2 > probe_norm * loss + 1e-12:
                    raise ArithmeticError("current exceeds observable purity budget")
                current_squares += source**2
                sharp_losses += loss
            if t in stops:
                vals = np.linalg.eigvalsh(rho)
                if abs(np.trace(rho) - 1) > 2e-11 or vals.min() < -1e-12:
                    raise ArithmeticError("invalid marginal")
                stats = {
                    "source": source,
                    "remote": remote,
                    "pre_purity": pre_purity,
                    "post_purity": post_purity,
                    "sum_current_squared": current_squares,
                    "sum_internal_purity_loss": sharp_losses,
                    "total_loss": initial - post_purity,
                }
                output[f"{hand}/{t}"] = stats
                for station, rng in enumerate(rngs):
                    q = data["accept"] / 3
                    for name, h in (("pre", pre_purity), ("post", post_purity)):
                        raw[f"long/{hand}/{t}/{station}/{name}"] = draw(
                            rng,
                            [
                                (1 - q) ** 2,
                                q * (1 - q),
                                q * (1 - q),
                                q * q * (1 - h) / 2,
                                q * q * (1 + h) / 2,
                            ],
                        )
                    for name, effects in (
                        ("source", [np.kron(e, np.eye(3)) for e in data["cycle"]]),
                        (
                            "remote",
                            [
                                np.kron(np.eye(27), np.outer(v, v.conj()))
                                for v in data["analyzer"].T
                            ],
                        ),
                    ):
                        raw[f"long/{hand}/{t}/{station}/{name}"] = draw(
                            rng,
                            np.r_[
                                1 - q,
                                q * np.array([np.vdot(e, rho).real for e in effects]),
                            ],
                        )
            rho = after
    return output


def native_imprint(data, rngs, raw):
    # An external source-hand-controlled real-spin analyzer eigenstate is planted at the far port.
    for t in (2, 12):
        for station, rng in enumerate(rngs):
            probs = np.zeros((3, 3))
            for i, hand in enumerate(HANDS):
                probs[i, hand + 1] = data["accept"] / 3
            raw[f"pilot/{t}/{station}"] = draw(
                rng, np.r_[1 - data["accept"], probs.ravel()]
            )


def clean(value):
    if isinstance(value, (float, np.floating)):
        return round(float(value), 10)
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    return value


def run():
    data = instruments()
    rngs = [np.random.default_rng(s) for s in SEEDS]
    raw = {}
    runs, decoder = acquire_words(data, rngs, raw)
    tape = long_tape(data, rngs, raw)
    native_imprint(data, rngs, raw)
    packed = (json.dumps(raw, sort_keys=True, separators=(",", ":")) + "\n").encode()
    result = {
        "schema": "mv.ow05.stationary_current.v1",
        "status": "open",
        "filing": "HOLD",
        "shots": TRIALS,
        "station_seeds": SEEDS,
        "alpha": ALPHA,
        "family_size": LOOKS,
        "tag": data["tag"],
        "acceptance": data["accept"],
        "source_clock_offers": data["clocks"],
        "source_face": data["source"],
        "separate_probe": data["probe"],
        "polarimeter_axis": data["normal"].tolist(),
        "edge_calendar": data["boundary"] + data["inside"],
        "word_stops": STOP,
        "initial_plane_purity": 0.5,
        "current_hilbert_schmidt_squared": 48,
        "runs": runs,
        "word_decoder": decoder,
        "repeated_calendar": tape,
        "counts_sha256": hashlib.sha256(packed).hexdigest(),
    }
    return (
        json.dumps(clean(result), indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    ).encode(), packed


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result, raw = run()
    record, counts = HERE / "results.json", HERE / "counts.json.gz"
    if args.write:
        record.write_bytes(result)
        counts.write_bytes(gzip.compress(raw, mtime=0))
    elif record.read_bytes() != result or gzip.decompress(counts.read_bytes()) != raw:
        raise SystemExit("Fourth-port polarimetry or terminal banks changed")
    print(
        "Reproduced the finite instruments, original-start banks, word-conditioned readings and 642-offer comparison."
    )
