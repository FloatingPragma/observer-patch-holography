"""Read the original carrier and calorimeters without encoding a charged X tag."""

import argparse
from collections import defaultdict
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...observer_metrology.decay_products.__main__ import completions
from ...row_09.recapture import __main__ as recapture
from ...row_11.large_slice.lepton_search.shared_gauge_link import __main__ as link
from ..daughter_reservoir import __main__ as dressed

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (246521, 246529)
STARTS = 2**23
EPS = 2e-10
EXPOSURES = (96, 192, 384)


def same_carrier(returns):
    """Reconstruct the physical factor in the original cyclic address blocks."""
    setup = recapture.source
    instrument = setup.source
    prior = json.loads(setup.PRIOR.read_bytes())
    census = json.loads(setup.cyclic.CENSUS.read_bytes())
    assert prior["census_sha256"] == digest(setup.cyclic.CENSUS)
    settings = instrument.sphere_sources(census)
    rng = np.random.default_rng(setup.cyclic.SEED)
    booked = {n: instrument.book(np.sqrt(2) / n, rng) for n in setup.cyclic.MESHES}
    rotate = instrument.gate(booked[setup.d.MESH]["contrast"])
    axis = Rotation.from_matrix(rotate).as_rotvec()
    axis /= np.linalg.norm(axis)
    _, vectors = np.linalg.eigh(1j * instrument.mv.hat(axis))
    carrier = vectors[:, 2]
    np.testing.assert_allclose(np.vdot(axis, carrier), 0, atol=EPS)
    observations = {}
    for chart in recapture.CHARTS:
        analyzer, stock = instrument.selector(settings[chart]["phase"], rng)
        original = prior["runs"][chart]["selector_stock"]["minus_aa_bb_ab"]
        assert stock["minus_aa_bb_ab"] == original
        by_address = np.outer(analyzer, analyzer.conj())
        mixer = np.kron(by_address, rotate) + np.kron(np.eye(3) - by_address, np.eye(3))
        steps = mixer.reshape(3, 3, 3, 3)
        residuals = []
        for i in range(3):
            residual = np.linalg.norm(
                steps[i, :, i, :] @ carrier - returns[chart][i] * carrier
            )
            assert residual < EPS
            residuals.append(float(residual))
        observations[chart] = {
            "selector_stock": original,
            "material_factor_residual_by_address": residuals,
            "sector_of_physical_circular_stock": 0,
        }
    return carrier, axis, observations


def analyze(wave, left, right):
    """Resolve both six-level sectors, both local orbital analyzers and flux."""
    bank = defaultdict(float)
    for ql, qr, hl, hr in product((0, 1), repeat=4):
        blades = (left[ql], right[qr])
        proj = [np.outer(v, v.conj()) for v in blades]
        operators = [
            p if hit else np.eye(3) - p for p, hit in zip(proj, (hl, hr), strict=True)
        ]
        local = wave[3 * ql : 3 * (ql + 1), 3 * qr : 3 * (qr + 1), :]
        result = np.einsum("ai,bj,ijk->abk", *operators, local)
        for k, probability in zip(
            link.LEVELS, np.sum(abs(result) ** 2, axis=(0, 1)), strict=True
        ):
            if probability > EPS:
                bank[ql, qr, hl, hr, int(k)] += float(probability)
    return bank


def material_aperture(ray, host, turn, direction, retained, charge, charge_ray):
    """On the actual seam, a retained comparison may exchange the same physical stock."""
    origin = link.tag(ray, charge)
    cold = link.tag(host, False)
    joints = (origin, cold) if direction > 0 else (cold, origin)
    initial = link.ready(*joints)
    if retained:
        exchanged = link.exchange(initial, link.dressed_exchange())
        branches = [(p, (initial + p * exchanged) / 2) for p in (1, -1)]
    else:
        branches = [(0, initial)]
    result = {}
    for offered, state in branches:
        active = np.eye(6) if offered == 1 else turn
        moved = link.local_turn(state, active)
        analyzer = (active[:3, :3] @ ray, active[3:, 3:] @ charge_ray)
        for word, p in analyze(moved, analyzer, analyzer).items():
            ql, qr, _, _, flux = word
            assert ql + qr == charge
            assert flux == qr - int(charge and direction < 0)
            result[offered, *word] = p
    assert abs(sum(result.values()) - 1) < EPS
    return result


def join(service, line, stop, aperture, low_start):
    output = defaultdict(float)
    for (flag, tag, at_home), p in service.outcomes(
        recapture.LOW if low_start else recapture.MIDDLE, 0, stop
    ).items():
        if p <= EPS:
            continue
        if flag == "R":
            output[
                (flag, tag, at_home, 0, -1, -1, -1, -1, 0, "-", 0, "-", 0, at_home)
            ] += p
            continue
        neutral = dressed.neutral_law(service, at_home, stop)
        for c, n in product(aperture, neutral):
            output[flag, tag, at_home, *c, *n] += p * aperture[c] * neutral[n]
    assert abs(sum(output.values()) - 1) < 20 * EPS
    assert all(
        k[2] == line
        for k in output
        if k[0] == "K" and k[1] == recapture.LOW and not low_start
    )
    return output


def joined_sample(law, direction, seed, setting, line, charge):
    words = sorted(law)
    p = np.array([law[k] for k in words])
    p /= p.sum()
    rng = np.random.default_rng([seed, setting])
    raw = counts(rng, p, STARTS)
    np.testing.assert_allclose(raw / STARTS, p, rtol=0, atol=radius(STARTS))
    hit = 7 if direction > 0 else 6
    kind = {
        "circular_receiver": lambda k: k[hit] == 1,
        "signed_charge_arrival": lambda k: k[8] == direction,
        "circular_and_neutral_heat": lambda k: (
            k[2] == line
            and k[hit] == 1
            and (k[9:11] == ("K", 2) or k[11:13] == ("K", 2))
        ),
    }
    events = {}
    for name, condition in kind.items():
        index = [i for i, k in enumerate(words) if condition(k)]
        total = int(raw[index].sum())
        expected = float(p[index].sum())
        assert abs(total / STARTS - expected) <= radius(STARTS)
        events[name] = [total, expected]
    if not charge:
        assert events["signed_charge_arrival"][0] == 0
    return {"seed": seed, "counts": raw.tolist(), "events": events}


def individual_controls(service, menu, line, chart):
    """Check indistinguishability through the tested same-event heat meter."""
    energy = float(menu[line])
    laws = [
        dressed.neutral_law(service, b, stop) for stop in EXPOSURES for b in (0, line)
    ]
    source = service.outcomes(recapture.MIDDLE, 0, 192)
    refusal = 0
    assays = {}
    for name, entries in completions(energy).items():
        n = len(entries)
        table = np.array(list(product((0, 1), repeat=n)))
        weights = np.array(entries)
        occupancy, individual_energy = table.sum(axis=1), table @ weights[:, 0]
        allowed = np.eye(2**n)[:, [0, 2**n - 1]]
        np.testing.assert_allclose(
            allowed.T @ np.diag(individual_energy) @ allowed,
            np.diag([0, energy]),
            rtol=0,
            atol=EPS,
        )
        # Each recorded branch resolves the final macro-mode and has an
        # independently acquired detector law. Lift and check that branch.
        largest = 0.0
        for k, bank in enumerate(laws):
            column = k % 2
            for word, probability in bank.items():
                if probability <= EPS:
                    continue
                result = int(word[-1] != 0)
                native = np.zeros((2, 2))
                native[result, column] = np.sqrt(probability)
                expanded = allowed @ native @ allowed.T
                error = np.linalg.norm(expanded @ allowed - allowed @ native)
                largest = max(largest, float(error))
                np.testing.assert_allclose(
                    allowed.T @ expanded.T @ expanded @ allowed,
                    native.T @ native,
                    atol=EPS,
                    rtol=0,
                )
                refusal += int(word[0] == "R")
        assert largest < EPS
        controlled = {
            (flag, tag, mode, int(occupancy[-1]) if mode == line else 0): p
            for (flag, tag, mode), p in source.items()
        }
        words = sorted(controlled)
        probabilities = np.array([controlled[k] for k in words])
        probabilities /= probabilities.sum()
        samplings = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, n, int(chart[1:]), len(assays)])
            draws = counts(rng, probabilities, STARTS)
            np.testing.assert_allclose(
                draws / STARTS, probabilities, atol=radius(STARTS), rtol=0
            )
            samplings.append(draws.tolist())
        assays[name] = {
            "same_heat_branch_residual": largest,
            "supplied_count_words": words,
            "independent_count_banks": samplings,
            "individual_product_count_in_occupied_control": int(occupancy[-1]),
            "individual_resolved_energies": weights[:, 0].tolist(),
            "individual_signed_momenta": weights[:, 1].tolist(),
            "individual_charge_labels": weights[:, 3].tolist(),
        }
    assert refusal
    return assays


def acquire():
    archive_path = recapture.source.HERE / "results.json"
    archive = json.loads(archive_path.read_bytes())
    assert archive["cyclic_sha256"] == digest(recapture.source.PRIOR)
    calorimeter_path = recapture.HERE / "results.json"
    calorimeter = json.loads(calorimeter_path.read_bytes())
    values = recapture.source.source_words(
        json.loads(recapture.source.PRIOR.read_bytes())
    )
    ray, axis, reference = same_carrier(values)
    mark, clear, turns, booking = dressed.booked_source()
    instruments = {
        "ordinary": (axis, 1, False, 0),
        "retained": (axis, 1, True, 0),
        "reversed": (axis, -1, True, 0),
        "archived_blank": (clear, 1, False, 0),
        "archived_receiver": (clear, 1, True, 0),
        "marked_standard": (axis, 1, True, 1),
        "reversed_marked": (axis, -1, True, 1),
    }
    apertures = {}
    for i, turn in enumerate(turns):
        for name, (host, direction, retained, charge) in instruments.items():
            p = material_aperture(
                ray if not charge else mark,
                host,
                turn,
                direction,
                retained,
                charge,
                mark,
            )
            circular_key = 4 if direction > 0 else 3
            if name in ("ordinary", "retained", "reversed"):
                rate = sum(q for k, q in p.items() if k[circular_key] == 1)
                np.testing.assert_allclose(rate, 0.5 * retained, atol=EPS, rtol=0)
            if charge:
                hit = sum(q for k, q in p.items() if k[-1] == direction)
                np.testing.assert_allclose(hit, 0.5, atol=EPS, rtol=0)
            apertures[i, name] = p
    output = {}
    for chart in recapture.CHARTS:
        menu, _ = recapture.detector.mode_menu(
            values[chart], recapture.source.source.OMEGA, True
        )
        service = recapture.Service(values[chart], menu)
        ((low, line),) = service.edges[recapture.MIDDLE, 0]
        assert low == recapture.LOW
        controls = individual_controls(service, menu, line, chart)
        records = {}
        for stop in EXPOSURES:
            for i in range(len(turns)):
                for index, (option, (_, direction, _, charge)) in enumerate(
                    instruments.items()
                ):
                    for cold in (False, True):
                        if cold and option not in ("ordinary", "retained"):
                            continue
                        law = join(service, line, stop, apertures[i, option], cold)
                        seed = (
                            (int(chart[1:]) * 384 + stop) * 100
                            + i * 20
                            + 2 * index
                            + cold
                        )
                        banks = [
                            joined_sample(law, direction, s, seed, line, charge)
                            for s in SEEDS
                        ]
                        if option in ("ordinary", "retained") and not cold:
                            p = calorimeter["panels"][
                                f"{chart}/{chart}/{chart}/{stop}/retained"
                            ]["events"]["first_or_second_up"]["p"]
                            np.testing.assert_allclose(
                                banks[0]["events"]["circular_and_neutral_heat"][1],
                                p / 2 if option == "retained" else 0,
                                atol=EPS,
                                rtol=0,
                            )
                        records[
                            f"{stop}/{i}/{option}/{'cold' if cold else 'middle'}"
                        ] = {
                            "words": sorted(law),
                            "probabilities": [
                                round(law[key], 12) for key in sorted(law)
                            ],
                            "banks": banks,
                        }
        output[chart] = {
            "line": line,
            "panels": records,
            "individual_controls": controls,
        }
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "original_passive_source_sha256": digest(archive_path),
        "source_cyclic_parent_sha256": digest(recapture.source.PRIOR),
        "earlier_tandem_calorimeter_sha256": digest(calorimeter_path),
        "reference": reference,
        "archive_seam": booking,
        "word_order": [
            "source_flag",
            "home_selector_tag",
            "initial_neutral_mode",
            "offer_sign",
            "left_charge",
            "right_charge",
            "left_circular_hit",
            "right_circular_hit",
            "independent_electric_link",
            "receiver1_flag",
            "receiver1_tag",
            "receiver2_flag",
            "receiver2_tag",
            "remaining_neutral_mode",
        ],
        "starts": STARTS,
        "charts": output,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = (json.dumps(acquire(), indent=2, allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(text, mtime=0))
    else:
        assert gzip.decompress(RECEIPT.read_bytes()) == text
    print("Verified original carrier, signed current and aggregate neutral records.")


if __name__ == "__main__":
    main()
