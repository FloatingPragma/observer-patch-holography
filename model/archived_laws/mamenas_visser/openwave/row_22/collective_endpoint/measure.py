"""Replay the collective face return and its transported-reference comparisons."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_24.current_coincidence import held_release
from ...row_24.current_coincidence.coherent_arrival import turn
from ..archive_colour_families import measure as archive
from ..work_endpoints.measure import TRACE_RAY, colour

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
ROOT = np.exp(2j * np.pi / 3)
SHOTS = 2**34
SEEDS = (302451, 302459)
WORDS = tuple(product((1, -1), repeat=3))
ORDERS = (((0, 1), (1, 2), (0, 2)), ((0, 2), (1, 2), (0, 1)))
TRACE_CODE = TRACE_RAY.reshape(9, 1)
F = {"root_plus": ROOT, "root_minus": ROOT.conjugate(), "y": 1j, "bright": 1}
TOL = 4e-12


def check(a, b):
    np.testing.assert_allclose(a, b, atol=TOL, rtol=0)


def reference_check(minority, edge):
    identity = sum(archive.law.seam_kraus(edge, 0))
    check(identity, np.eye(6))
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    plus = (np.eye(36) + swap) / 2
    label = np.arange(3) + 3 * minority
    ref = np.arange(3) + 3 * (1 - minority)
    outward = np.ravel_multi_index(
        np.meshgrid(label, ref, indexing="ij"), (6, 6)
    ).ravel()
    return_address = np.ravel_multi_index(
        np.meshgrid(ref, label, indexing="ij"), (6, 6)
    ).ravel()
    move = plus[np.ix_(return_address, outward)]
    back = plus[np.ix_(outward, return_address)]
    check(back @ move, np.eye(9) / 4)
    # Sign mismatch, a stay on the right sign, then the second visit.
    return [0.5, 0.25, 0.125, 0.0625], 1 / 16


def positions(sectors):
    """Index the three terminal minority addresses in the same orbital order."""
    indices = []
    for i in range(3):
        tags = [sectors[1]] * 3
        tags[i] = sectors[0]
        grid = np.meshgrid(*(np.arange(3) + 3 * bit for bit in tags), indexing="ij")
        indices.append(np.ravel_multi_index(grid, (6, 6, 6)).ravel())
    return indices


def gram(wave):
    return wave.T @ wave


def book(raw, ports, settings, pair, sign):
    edges = tuple(sorted(ports[p] for p in pair))
    booked = settings[edges] if sign < 0 else 0
    rotation = sim.rotation(*edges, booked)
    check(rotation.imag, 0)
    return turn((raw + sign * raw.swapaxes(*pair)) / 2, pair, rotation.real)


def compile_word(ports, sectors, settings, order, word):
    idx = positions(sectors)
    raw = np.eye(216)[:, idx[0]].reshape(6, 6, 6, 27)
    prior = np.eye(27)
    lost = []
    for pair, sign in zip(order, word, strict=True):
        raw = book(raw, ports, settings, pair, sign)
        next_gram = gram(raw.reshape(216, 27))
        lost.append(prior - next_gram)
        prior = next_gram
    blocks = [raw.reshape(216, 27)[i] for i in idx]
    check(sum(map(gram, blocks)), prior)
    lost.extend(map(gram, blocks[1:]))
    check(gram(blocks[0]) + sum(lost), np.eye(27))
    return blocks[0], lost


def weight(wave):
    return float(np.vdot(wave, wave).real)


def follow(amplitude, operator, repeats):
    gate, failed = operator
    wave = amplitude
    loss = []
    for _ in range(repeats):
        loss.extend(float(np.vdot(wave, effect @ wave).real) for effect in failed)
        wave = gate @ wave
    check(sum(loss) + weight(wave), weight(amplitude))
    return wave, np.array(loss)


def source_frames(frames, sectors, neutral):
    real = np.column_stack([frame[:, 0] for frame in frames])
    ends = np.kron(real[:, :1], real[:, 1:2])
    ref = real[:, 2:]
    pair_frame = np.kron(*frames[:2])
    arms = {
        "formed": (np.kron(ends, ref), 1.0),
        "tracial_reference": (np.kron(ends, np.eye(3) / np.sqrt(3)), 1.0),
        "trace_pair": (np.kron(pair_frame @ TRACE_CODE, ref), 1.0),
        "tracial_pair": (np.kron(np.eye(9) / 3, ref), 1.0),
    }
    if tuple(sectors) == (1, 0, 0):
        for name, ray in (
            ("upper_emission", neutral),
            ("conjugate_emission", neutral.conj()),
        ):
            arms[name] = (np.kron(np.kron(real[:, :1], ray[:, None]), ref), 0.5)
    for incoming, _ in arms.values():
        check(weight(incoming), 1)
    return arms, pair_frame


def envelope(analysis, wave, admitted, reference, losses, *, keep_paths=False):
    norm = weight(wave)
    p_ref = reference[1]
    resolved = abs(analysis.conj().T @ wave) ** 2
    probabilities = resolved.T.ravel() if keep_paths else resolved.sum(axis=1)
    check(probabilities.sum(), norm)
    return np.r_[
        1 - admitted,
        admitted * np.array(reference[0]),
        admitted * p_ref * np.asarray(losses),
        admitted * p_ref * probabilities,
    ]


def fusion(rng, wave, frame, admission, reference, losses, *, keep_paths=False):
    """Read the joint two-endpoint coincidences with the third port unresolved."""
    cov = np.kron(frame, np.eye(3))
    banks = []
    for basis in colour.AXES:
        axes = np.kron(np.kron(basis, basis.conj()), np.eye(3))
        probabilities = envelope(
            cov @ axes, wave, admission, reference, losses, keep_paths=keep_paths
        )
        bank = counts(rng, probabilities, SHOTS)
        terminal = 27 * (wave.shape[1] if keep_paths else 1)
        by_path = bank[-terminal:].reshape(-1, 3, 3, 3).sum(axis=-1)
        entry = {
            "failures": bank[:-terminal].tolist(),
            "tags": by_path.sum(axis=0).tolist(),
        }
        if keep_paths:
            entry["tags_by_address_history"] = by_path.tolist()
        banks.append(entry)
    computed = None
    if min(sum(map(sum, b["tags"])) for b in banks) > 0:
        hits = [
            (sum(b["tags"][i][i] for i in range(3)), sum(map(sum, b["tags"])))
            for b in banks
        ]
        estimate = (sum(h / n for h, n in hits) - 1) / 3
        band = sum(radius(n) for _, n in hits) / 3
        test = np.kron(frame @ TRACE_CODE, np.eye(3))
        expectation = weight(test.conj().T @ wave) / weight(wave)
        assert abs(estimate - expectation) <= band + TOL
        computed = {
            "value": expectation,
            "interval": [max(0, estimate - band), min(1, estimate + band)],
        }
    return {"banks": banks, "trace": computed}


def flagged(rng, ports, sectors, settings, word, amplitude, frame, ref):
    """Copy each minority address and keep the outcomes in the fusion ledger."""
    idx = positions(sectors)
    raw = np.zeros((216, 1), float)
    raw[idx[0]] = amplitude.real
    check(amplitude.imag, 0)
    branches = {(): raw.reshape(6, 6, 6, 1)}
    losses = {}
    for pair, sign in zip(ORDERS[0], word, strict=True):
        advanced = {}
        for history, wave in branches.items():
            chosen = book(wave, ports, settings, pair, sign).reshape(216, 1)
            losses[history, "wrong_sign"] = weight(wave) - weight(chosen)
            for address, rows in enumerate(idx):
                copied = np.zeros_like(chosen)
                copied[rows] = chosen[rows]
                advanced[(*history, address)] = copied.reshape(6, 6, 6, 1)
        branches = advanced
    kept = {}
    for history, wave in branches.items():
        if history[-1] == 0:
            accepted = wave.reshape(216, 1)[idx[0]]
            singular = np.linalg.svd(accepted.reshape(3, 9), compute_uv=False)
            check(singular[1:], 0)
            kept[history] = accepted
        else:
            losses[history, "wrong_home"] = weight(wave)
    arrived = np.column_stack(list(kept.values()))
    check(sum(losses.values()) + weight(arrived), 1)
    result = fusion(rng, arrived, frame, 1, ref, list(losses.values()), keep_paths=True)
    if result["trace"] is not None:
        assert result["trace"]["value"] <= 1 / 3 + TOL
    return {
        "word": word,
        "failure_histories": list(losses),
        "accepted_histories": list(kept),
        "fusion": result,
    }


def detector(rng, branches, ref, admission, phase):
    (forward, f_lost), (reverse, r_lost) = branches
    accepted = (weight(forward) + weight(reverse)) / 2
    # Disjoint failure flags retain their attempted arms. Only the common
    # accepted branch is recombined by the coherent meter.
    dark = weight(forward - phase * reverse) / 4
    p = np.r_[
        1 - admission,
        admission * np.array(ref[0]),
        admission * ref[1] * np.r_[f_lost / 2, r_lost / 2, dark, accepted - dark],
    ]
    sampled = counts(rng, p, SHOTS)
    hits = int(sampled[-2:].sum())
    expected = dark / accepted if accepted > TOL else None
    bounds = None
    if hits and expected is not None:
        point = sampled[-2] / hits
        band = radius(hits)
        assert abs(point - expected) <= band + TOL
        bounds = [max(0, point - band), min(1, point + band)]
    return {
        "counts": sampled.tolist(),
        "accepted": hits,
        "dark": expected,
        "interval": bounds,
    }


def face_banks(rng, compiled, arms, frame, ref):
    reports = {}
    for name, (amplitude, admitted) in arms.items():
        pulse_data = []
        for word, pair in zip(WORDS, compiled, strict=True):
            reports_by_lap = {}
            for laps in (1, 3):
                branches = [follow(amplitude, op, laps) for op in pair]
                readings = {
                    key: detector(rng, branches, ref, admitted, phase)
                    for key, phase in F.items()
                }
                if name not in ("upper_emission", "conjugate_emission"):
                    for key in ("root_plus", "root_minus"):
                        if readings[key]["dark"] is not None:
                            assert readings[key]["dark"] >= 0.25 - TOL
                    if readings["y"]["dark"] is not None:
                        check(readings["y"]["dark"], 0.5)
                reports_by_lap[laps] = readings
                if laps == 1:
                    forward, loss = branches[0]
                    fusion_read = fusion(rng, forward, frame, admitted, ref, loss)
            pulse_data.append(
                {"word": word, "phase": reports_by_lap, "fusion": fusion_read}
            )
        reports[name] = {
            "prelaunch_fusion": fusion(rng, amplitude, frame, admitted, ref, []),
            "words": pulse_data,
        }
    if "upper_emission" in reports:
        for up, down in zip(
            reports["upper_emission"]["words"],
            reports["conjugate_emission"]["words"],
            strict=True,
        ):
            for lap in (1, 3):
                a, b = up["phase"][lap], down["phase"][lap]
                if a["root_plus"]["dark"] is not None:
                    check(a["root_plus"]["dark"], b["root_minus"]["dark"])
    return reports


def calibrations(rng, amplitude, pulse, ref):
    readings = {}
    for laps in (1, 3):
        wave, miss = follow(amplitude, pulse, laps)
        for label, root in (("plus", ROOT), ("minus", ROOT.conjugate())):
            # The fixed phase is installed on one copy of the same itinerary.
            target = root**laps
            correct = detector(
                rng, [(target * wave, miss), (wave, miss)], ref, 1, target
            )
            opposite = detector(
                rng, [(target * wave, miss), (wave, miss)], ref, 1, target.conjugate()
            )
            assert correct["counts"][-2] == 0 and correct["accepted"] > 0
            if laps == 1:
                check(opposite["dark"], 0.75)
            else:
                assert opposite["counts"][-2] == 0
            readings[f"{label}/{laps}"] = {"matched": correct, "conjugate": opposite}
    return readings


def run():
    old = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    source_run = json.loads(archive.RUN.read_bytes())
    assert digest(archive.RUN) == old["source"]["run_sha256"]
    assert digest(Path(archive.__file__)) == old["source"]["instrument_sha256"]
    archive.verify_excerpt(old["excerpts"], source_run["archive"], old["source"])
    _, _, components = held_release.source_laws()
    _, neutral, emitter_law, admission = components["emitted"]
    check(admission.sum(), 0.5)
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    panels = []
    for owner in old["excerpts"]:
        held = archive.replay_owner(owner)
        banks = np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype="u1").reshape(
            1000, 33
        )
        source_word = owner["sector_word"]
        for stop, (frames, _) in held.items():
            masks = banks[stop - 1, :30]
            settings = {
                seam: int(mask).bit_count()
                for seam, mask in zip(archive.law.LABELLING, masks, strict=True)
            }
            for marks in (1, 2):
                face = next(
                    (
                        f
                        for f in archive.FACES
                        if sum((source_word >> p) & 1 for p in f) == marks
                    ),
                    None,
                )
                if face is None:
                    continue
                minority = int(marks == 1)
                ports = tuple(
                    sorted(
                        face, key=lambda p: (((source_word >> p) & 1) != minority, p)
                    )
                )
                sectors = tuple((source_word >> p) & 1 for p in ports)
                ref = reference_check(minority, tuple(sorted((ports[0], ports[2]))))
                compiled = [
                    [
                        compile_word(ports, sectors, settings, order, word)
                        for order in ORDERS
                    ]
                    for word in WORDS
                ]
                arms, frame = source_frames(frames[list(ports)], sectors, neutral[:3])
                stations = []
                for seed, rng in zip(SEEDS, rngs, strict=True):
                    real = face_banks(rng, compiled, arms, frame, ref)
                    calibration = {
                        arm: calibrations(rng, arms[arm][0], compiled[0][0], ref)
                        for arm in ("formed", "tracial_reference")
                    }
                    copied = np.random.default_rng([seed, len(panels), 1])
                    location_reads = [
                        flagged(
                            copied,
                            ports,
                            sectors,
                            settings,
                            word,
                            arms["formed"][0],
                            frame,
                            ref,
                        )
                        for word in WORDS
                    ]
                    stations.append(
                        {
                            "sources": real,
                            "controls": calibration,
                            "address_copy_control": location_reads,
                        }
                    )
                panels.append(
                    {
                        "owner": owner["owner"],
                        "sweep": stop,
                        "ports": ports,
                        "sectors": sectors,
                        "stations": stations,
                    }
                )
    paths = (
        HERE / "DESIGN.md",
        Path(__file__),
        archive.RECEIPT,
        archive.RUN,
        Path(archive.__file__),
    )
    return {
        "sha256": {p.name: digest(p) for p in paths},
        "seeds": SEEDS,
        "starts": SHOTS,
        "reference_failure_order": [
            "out_wrong_sign",
            "out_stay",
            "back_wrong_sign",
            "back_stay",
        ],
        "lap_failure_order": [
            "wrong_sign_1",
            "wrong_sign_2",
            "wrong_sign_3",
            "minority_at_B",
            "minority_at_R",
        ],
        "emitted_source_law": emitter_law.tolist(),
        "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = (json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif body != gzip.decompress(RECEIPT.read_bytes()):
        raise ValueError("Collective endpoint replay differs from the deposited counts")
    print(
        "Verified the transported reference, collective returns, and unfiltered endpoint fusion."
    )


if __name__ == "__main__":
    main()
