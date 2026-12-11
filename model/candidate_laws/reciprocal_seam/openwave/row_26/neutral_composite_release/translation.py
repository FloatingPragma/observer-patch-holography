"""Forecast rigid translation work from the independently counted singlet apertures."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from math import ceil, floor, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags

from ....electric import CHARGE_THIRDS, swap_term
from ...row_14.neutral_singlet_profile import measure as meter

HERE = Path(__file__).resolve().parent
RIM = meter.rings.TARGET
# Orient the shared edge clockwise on the same deposited ten-holder circuit.
AUX = [RIM[4], RIM[5], 1557804867, 1557804865, 1557804674, 1557804675]
SHOTS = 2**22
SCALE = 10**6


def source_mask(loop):
    """Positive circulation on the supplied path, expressed at the ten rim owners."""
    route = set(pairwise([*loop, loop[0]]))
    return np.array([int((a, b) in route) - int((b, a) in route)
                     for a, b in pairwise([*RIM, RIM[0]])])


def forecast(background, cuts):
    # Each aperture is measured in e. Each member of a reflected pair has
    # half the difference of two nested sums. Cancel shared cut uncertainties
    # algebraically before taking the interval. Flux is in thirds of e.
    paired = background[:4] + background[4:8][::-1]
    coefficients = np.diff(paired) * (-1 / 6)
    bounds = np.array([cuts[str(n)]["interval_millionths"] for n in (6, 4, 2)])
    pieces = coefficients[:, None] * bounds / SCALE
    return [int(floor(sum(pieces.min(axis=1)) * SCALE)),
            int(ceil(sum(pieces.max(axis=1)) * SCALE))]


def translation_scores(charges, background, gain):
    """Read both endpoint electric energies on each branch of the translation."""
    scores = []
    for row in charges:
        # Colours have the same unit charge and the same vacancy-swap amplitude.
        labels = [1 if q == 1 else 5 for q in row] + [0, 0]
        flux = background + np.cumsum([CHARGE_THIRDS[a] for a in labels])
        initial = int(flux @ flux)
        for j in reversed(range(8)):
            step = swap_term(labels[j], labels[j + 1], int(flux[j]))
            assert step.amplitude == 1 and step.left == 0
            labels[j], labels[j + 1], flux[j] = step.left, step.right, step.flux
        assert [CHARGE_THIRDS[a] for a in labels] == [0, *row, 0]
        scores.append(gain * (int(flux @ flux) - initial))
    return np.array(scores)


def work_bank(label, scores, weights, banks):
    bins, indices = np.unique(scores, return_inverse=True)
    probs = np.bincount(indices, weights=weights)
    seed = int.from_bytes(sha256(label.encode()).digest()[:16], "big")
    counts = np.random.default_rng(seed).multinomial(SHOTS, probs / probs.sum())
    mean = float(counts @ bins) / (18 * SHOTS)
    radius = float(np.ptp(bins)) / 18 * sqrt(log(2 * banks / 0.01) / (2 * SHOTS))
    return {"electric_work_numerators_over_18": bins.tolist(), "counts": counts.tolist(),
            "mean_millionths": round(mean * SCALE),
            "interval_millionths": [floor((mean - radius) * SCALE), ceil((mean + radius) * SCALE)]}


def run():
    archive_path = meter.HERE / "readings.json"
    archive = json.loads(archive_path.read_bytes())
    assert archive["manifest_sha256"] == meter.rings.MANIFEST and archive["observers"] == RIM[:8]
    assert archive["electric_singlet"]["exact_lines_below_cutoff"] == 1
    aperture = meter.HERE.parents[1] / "row_04/phase-aperture.json"
    chart = json.loads(aperture.read_bytes())
    assert chart["manifest_sha256"] == meter.rings.MANIFEST
    enrolled = {(a, b) for a, b, rank, _, _, flux in chart["gateways"]
                if rank is not None and flux is not None}
    assert all(tuple(sorted(e)) in enrolled for e in pairwise([*AUX, AUX[0]]))
    charge, flux, _, _, _, lift, _, exchange = meter.make_registers()
    h = exchange / 2 + diags(np.sum(flux**2, axis=1) / 18)
    energies, vectors = eigh((lift.T @ h @ lift).toarray())
    assert energies[0] < 2 < energies[1]
    psi = lift @ vectors[:, 0]
    words, index = np.unique(charge, axis=0, return_inverse=True)
    weights = np.bincount(index, weights=psi**2)
    assert np.allclose(weights @ words, (weights @ words)[::-1], atol=1e-12, rtol=0)
    source_path = HERE / "source.json"
    source = json.loads(source_path.read_bytes())
    assert source["manifest_sha256"] == archive["manifest_sha256"]
    assert source["target_path"] == [RIM[-1], *RIM[:-1]]
    assert source["closed_circuits"]["hexagon"] == AUX
    cuts = archive["electric_singlet"]["seam_cuts"]
    settings = (
        ("vacuum_source", "rim", 0, 1),
        ("uniform_positive", "rim", 1, 1),
        ("uniform_negative", "rim", -1, 1),
        ("disjoint_source", "reference", 1, 1),
        ("local_positive", "hexagon", 1, 1),
        ("local_negative", "hexagon", -1, 1),
        ("local_double", "hexagon", 2, 1),
        ("electric_work_parked", "hexagon", 1, 0),
    )
    arms = {}
    loaded = {}
    for name, loop, winding, gain in settings:
        panel = f"{loop}/{winding}"
        mask = np.roll(source["panels"][panel]["target_oriented_thirds"], -1)
        assert np.array_equal(mask, winding * source_mask(source["closed_circuits"][loop]))
        scores = translation_scores(words, mask, gain)
        assert np.array_equal(scores, -2 * gain * (words @ mask[:8]))
        predicted = forecast(gain * mask, cuts)
        bank = work_bank("row26/rigid/" + name, scores, weights, len(settings))
        lo, hi = bank["interval_millionths"]
        assert lo <= predicted[1] and hi >= predicted[0]
        if name.startswith("local"):
            assert (hi < 0 and predicted[1] < 0) or (lo > 0 and predicted[0] > 0)
        arms[name] = {"source_panel": panel, "rim_flux_thirds": mask.tolist(), "electric_gain": gain,
                      "forecast_millionths": predicted, **bank}
        if loop == "hexagon" and gain:
            # Turn on after the original filter and before translating it.
            # The other five source edges carry no probe flux. The six sharp
            # initial source edges and the off-target word are read separately.
            assert source["source_loop_initial_oriented_thirds"][loop] == ["0"] * 6
            bare = Fraction(source["panels"][panel]["deposited_electric_work"])
            prefix = words.cumsum(axis=1)
            rim_change = ((prefix + mask[:8])**2 - prefix**2).sum(axis=1)
            combined = rim_change + 5 * winding**2
            assert 18 * bare == 6 * winding**2
            held = work_bank("row26/loaded/" + name, combined, weights, 3)
            # Reflection and total neutrality give <F_4> = <q_4>.
            expected = [floor(bare * SCALE - predicted[1]), ceil(bare * SCALE - predicted[0])]
            lo, hi = held["interval_millionths"]
            assert lo <= expected[1] and hi >= expected[0]
            loaded[name] = {"bare_work": str(bare), "forecast_millionths": expected, **held}
    return {"manifest_sha256": meter.rings.MANIFEST, "singlet_meter_sha256": sha256(archive_path.read_bytes()).hexdigest(),
            "aperture_sha256": sha256(aperture.read_bytes()).hexdigest(),
            "source_receipt_lf_sha256": sha256(source_path.read_text(encoding="utf-8").encode()).hexdigest(),
            "positive_circulation_loop": AUX, "occupied_before": RIM[:8], "occupied_after": RIM[1:9],
            "shots_per_arm": SHOTS, "arms": arms, "source_work_on_loaded_probe": loaded}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "translation.json"
    acquired = run()
    if args.verify:
        if acquired != json.loads(path.read_bytes()):
            raise SystemExit("Rigid translation work readings differ from the saved bank")
    else:
        path.write_text(json.dumps(acquired, indent=2) + "\n", encoding="utf-8", newline="\n")
