import copy
from itertools import product
import json
from pathlib import Path

import pytest

from model.candidate_laws.reciprocal_seam.electric import repair_terms
from model.experiments.joined_seam.replay import LOADS
from model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference import camera


def test_two_control_apertures_against_the_independent_native_book():
    book = json.loads((camera.HERE.parent / "primary-reference.json").read_bytes())
    report = camera.reproduce()
    assert book["run_manifest_sha256"][report["run"]] == report["manifest_sha256"]
    assert book["same_on_both_cuts"]
    rows = report["source_rows"]
    for label, births in (("ordinary", camera.ORIGINAL), ("held", camera.COFACIAL)):
        control = book["readings"][label]
        arm, = [a for a in report["apertures"] if a["births"] == births]
        assert [tuple(sorted(edge)) for edge in control["observing_births"]] == list(births)
        assert arm["two_birth_probability"] == control[
            "positive_birth_likelihood_given_fixed_book_and_independent_loads"]
        reversed_heads = [int(edge[0] != birth[0])
                          for edge, birth in zip(control["observing_births"], births, strict=True)]
        counts = control["weighted_accepted_independent_load_words"]
        for (x, y), weight in zip(control["word_order"], counts, strict=True):
            slot = 2 * (x ^ reversed_heads[0]) + (y ^ reversed_heads[1])
            assert arm["unreported_guards_summed"]["weights"][slot] == weight
        ranks = dict(zip(arm["schedule"], arm["service_ranks"], strict=True))
        assert len(ranks) == len(control["dependency_receipts"])
        for entry in control["dependency_receipts"]:
            a, b = entry["endpoints"]
            assert ranks[tuple(sorted((a, b)))] == entry["native_rank"]
            word = rows[a]["words"][rows[a]["peers"].index(b)]
            assert [word & 3, (word >> 2) & 3, word >> 4] == entry["preload_and_decision"]
        for entry in control["certified_signed_electric_receipts"]:
            a, b = entry["ordered_endpoints"]
            flux = [rows[u]["flux"][rows[u]["peers"].index(v)] for u, v in ((a, b), (b, a))]
            assert flux == entry["outward_charge_thirds"]


def test_original_and_shared_owner_histories():
    saved = json.loads((camera.HERE / "camera.json").read_bytes())
    assert json.loads(json.dumps(camera.reproduce())) == saved

    # Derive the sharp transition and the oriented strict flag from all seven
    # input slots and every electric-write branch, independently of measure().
    transfers = {}
    for left, right in product(range(7), repeat=2):
        branches = repair_terms(left, right)
        assert sum(t.amplitude**2 for t in branches) == 1
        sharp = {(LOADS[t.left], LOADS[t.right],
                  None if t.collar is None else int(t.collar[1] > 0)) for t in branches}
        assert len(sharp) == 1
        key = LOADS[left], LOADS[right]
        transition, = sharp
        assert transfers.setdefault(key, transition) == transition

    for aperture in saved["apertures"]:
        owners = sorted({a for e in aperture["schedule"] for a in e})
        ranks = [(owners.index(a), owners.index(b)) for a, b in aperture["schedule"]]
        first, second = aperture["birth_indices"]
        counts = [0] * 4
        for opening in product(range(3), repeat=len(owners)):
            live = list(opening)
            flags = []
            for a, b in ranks:
                live[a], live[b], flag = transfers[live[a], live[b]]
                flags.append(flag)
            if flags[first] is not None and flags[second] is not None:
                counts[2 * flags[first] + flags[second]] += 5**opening.count(1)
        assert counts == aperture["unreported_guards_summed"]["weights"]
        assert 7**len(owners) == aperture["unreported_guards_summed"]["denominator"]


def test_cannot_drop_or_misread_an_earlier_comparison():
    saved = json.loads((camera.HERE / "camera.json").read_bytes())
    rows = {int(a): r for a, r in saved["source_rows"].items()}
    damaged = copy.deepcopy(rows)
    damaged.pop(1597173357)
    with pytest.raises(camera.OutsideCamera):
        camera.history(damaged, camera.SHARED_GUARD)
    damaged = copy.deepcopy(rows)
    peer = damaged[1597173357]
    slot = peer["peers"].index(1597173349)
    peer["words"][slot] += 1
    with pytest.raises(ValueError, match="reciprocal receipt"):
        camera.history(damaged, camera.SHARED_GUARD)


@pytest.mark.parametrize("target", ["census", "source_row"])
def test_offline_verifier_rejects_changed_camera_input(monkeypatch, target):
    source = camera.HERE / "camera.json"
    saved = json.loads(source.read_bytes())
    if target == "census":
        saved["camera_census"]["two_ended_births"] += 1
    else:
        saved["source_rows"]["1597173357"]["index"] += 1
    original = Path.read_bytes
    changed = json.dumps(saved).encode()
    monkeypatch.setattr(Path, "read_bytes", lambda p: changed if p == source else original(p))
    with pytest.raises(ValueError, match="Different camera census or source-row projection"):
        camera.reproduce()
