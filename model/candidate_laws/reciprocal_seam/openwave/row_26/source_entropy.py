"""Match regional load entropy, reciprocal echoes and repair work on the 1→3 insertion.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter
import json
from math import log
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...experiments.neutral_current.native_preparation import NativePreparation, build_table
from ...particles.source_intervention import journals
from ...thermal_probes.work.work_probe import observed, instrument, trial
from ..row_02.regional_insertion import RECORDS, REFERENCE_START, N, digest, require
from .regional_ranging import tag_instrument


HERE = Path(__file__).resolve().parent
RESULT = HERE / "source-entropy.json"


def modular_panel(blank, inserted, training=None):
    """Compute ΔS and the exact finite difference of D relative to one reference."""
    p, q = Counter(blank), Counter(inserted)
    reference = p if training is None else Counter(training)
    n = len(blank)
    require(len(inserted) == n > 0, "Reference portfolios differ in size")
    def entropy(counts):
        return -sum(v/n * log(v/n) for v in counts.values())

    delta_s = entropy(q) - entropy(p)
    support = sorted(p.keys() | q.keys())
    out = {"blank_counts": dict(sorted(p.items())), "inserted_counts": dict(sorted(q.items())),
           "delta_entropy_nats": delta_s}
    missing = [k for k in support if reference[k] == 0]
    total = sum(reference.values())
    if missing:
        # Both absolute expectations diverge. If no switch alters the unseen
        # cells, their contributions cancel pairwise for every positive filling
        # of those cells that keeps the measured odds on supported cells.
        identical = all(p[k] == q[k] for k in missing)
        paired = (sum((p[k]-q[k])/n * log(reference[k]/total) for k in support if reference[k])
                  if identical else None)
        return dict(out, missing_reference_support=missing, delta_modular_nats=None,
                    paired_score_nats_under_common_positive_reference_completion=paired)
    def relative(counts):
        return sum(v/n * log((v/n)/(reference[k]/total)) for k, v in counts.items())
    delta_k = sum((p[k]-q[k])/n * log(reference[k]/total) for k in support)
    delta_d = relative(q) - relative(p)
    require(abs(delta_s - delta_k + delta_d) < 1e-12, "Finite entropy identity fails")
    return dict(out, delta_modular_nats=delta_k, delta_relative_entropy_nats=delta_d)


def apertures(rows, sites, balls):
    """Regional terminal-load reports, summed over fixed listed detector stations."""
    loads = rows[:, 1]
    return [','.join(str(int(q)) for q in loads[sites])] + [str(int(loads[g].sum())) for g in balls]


def read(work, table, paired_readout=None):
    native = NativePreparation(work, table or build_table(work), seed=REFERENCE_START, level=1, release="20261201-coupled-v2")
    exe = work / "scheduled"
    subprocess.run(["c++", "-std=c++17", "-O3",
                    HERE.parents[1]/"runs/scheduled.cpp", "-o", exe], check=True)
    with np.load(RECORDS, allow_pickle=False) as src:
        stations = src["owners"].astype(int).tolist()
        require(stations == [1, 3] and int(src["first_seed"]) == REFERENCE_START
                and str(src["kernel"]) == native.kernel_hash, "Native cohort mismatch")
        donor, receiver = stations
        active = dict(zip(src["eligible"].tolist(), src["treated"], strict=True))
        deposited, slot = src["rows"], int(src["ports"][0])

    near = sorted({receiver, *map(int, native.graph[receiver])})
    wider = sorted(set(near).union(*[set(map(int, native.graph[s])) for s in near]))
    balls = [near, wider]
    blank_values, changed_values, seeds = [], [], []
    details = []
    for index in range(N):
        native.seed = REFERENCE_START + index
        blank = native.run({})
        require(np.array_equal(blank[stations], deposited[index]), "Reference receipt changed")
        if blank[donor, 4+slot] >> 4 >= 2:
            require(index not in active, "Unenrolled intervention")
            continue
        seeds.append(index)
        values = apertures(blank, stations, balls)
        blank_values.append(values)
        if index not in active:
            changed_values.append(values)
            continue
        formed = native.run({donor: (2, -1, -1, -1)})
        require(np.array_equal(formed[stations], active[index]) and
                np.flatnonzero(blank[:, 1] != formed[:, 1]).tolist() == stations,
                "Isolated insertion failed")
        changed_values.append(apertures(formed, stations, balls))
        history = observed(lambda k: (native.graph[k].tolist(), formed[k]))
        rank, partner, a, b, decision = history(donor)[2][0]
        require((partner, a, b, decision) == (receiver, 2, 0, 1), "No witnessed strict stroke")
        energy = instrument(history, [receiver, donor], rank)
        stroke = {model: trial((0, 2), ["repair"], energy, model)["net_gap_units"]
                  for model in ("site", "bond")}
        blank_history = observed(lambda k: (native.graph[k].tolist(), blank[k]))
        blank_energy = instrument(blank_history, [receiver, donor], rank)
        require(all(trial((0, 0), ["repair"], blank_energy, model)["net_gap_units"] == 0
                    for model in stroke), "The matched blank moves a work weight")
        # Each arm has its own completed journal. The null tag may relay only
        # through a witnessed preceding read; all returns include censored arms.
        words = [journals(native, row, exe, work)[0] for row in (blank, formed)]
        for journal, row in zip(words, (blank, formed), strict=True):
            reached = journal != 65535
            expected = np.broadcast_to(row[:, 0], journal.shape)
            require(np.array_equal((journal[reached] >> 2) & 3, expected[reached]),
                    "A reached record disagrees with its corroborated sharp load")
        require(np.array_equal(words[0] & 0xfff3, words[1] & 0xfff3),
                "A relay event or its incoming slot changed")
        if paired_readout is not None:
            paired_readout(native.seed, native.graph, (blank, formed), words)
        returns = []
        for journal in words:
            probe, _ = tag_instrument(native.graph, journal)
            returns.append([probe((k,), center=receiver) for k in range(len(journal)) if k != receiver])
        require(returns[0] == returns[1], "Receiver echo changed")
        booked = (blank[:,22]==1) & (formed[:,22]==1)
        settings = booked & (blank[:,23:31]==formed[:,23:31]).all(axis=1)
        hands_changed = int(np.any(blank[settings][:,[33,40,41,42,43]] !=
                                   formed[settings][:,[33,40,41,42,43]], axis=1).sum())
        details.append({"seed": native.seed, "blank_readings": values,
                        "formed_readings": changed_values[-1], "repair_work_gaps": stroke,
                        "mutually_reachable_ordered_station_pairs": int((words[0]!=65535).sum()),
                        "echoes_returned_to_3": sum(t is not None for t in returns[0]),
                        "all_79_echoes_match_including_no_return": True,
                        "direct_1_to_3_to_1": probe((receiver,), center=donor),
                        "matched_booked_hand_settings": int(settings.sum()),
                        "changed_hand_exposures_or_quadratures_at_matched_settings": hands_changed})

    require(len(details) == len(active), "Lost eligible source")
    panels = {}
    split = int(np.searchsorted(seeds, N//2))
    for label, a, b in zip(("two_station_word","radius_one_total","radius_two_total"),
                           zip(*blank_values, strict=True), zip(*changed_values, strict=True), strict=True):
        panels[label] = {"matched_finite_portfolio": modular_panel(a,b),
                         "held_out_second_seed_half_using_first_reference": modular_panel(a[split:],b[split:],a[:split])}
    paired_summary = {"echoes_offered_from_3": (len(native.graph)-1)*len(details),
                      "echoes_returned_from_3_in_each_arm": sum(t["echoes_returned_to_3"] for t in details),
                      "matched_booked_hand_settings": sum(t["matched_booked_hand_settings"] for t in details),
                      "changed_hand_exposures_or_quadratures_at_matched_settings":
                          sum(t["changed_hand_exposures_or_quadratures_at_matched_settings"] for t in details),
                      "repair_work_gap_histograms": {
                          model: dict(sorted(Counter(str(t["repair_work_gaps"][model]) for t in details).items()))
                          for model in ("site","bond")}}
    return {"level": 1, "registered_seam": stations, "unforced_native_preparations": N,
            "release_reference_sha256": digest(RECORDS), "kernel_sha256": native.kernel_hash,
            "mutually_enrolled": len(seeds), "eligible_switches": len(details),
            "receiver_centred_wiring_balls": balls, "regional_readings": panels,
            "paired_summary": paired_summary, "paired_switches": details,
            "aperture": "Gather the sharp terminal loads on the named detector sites. The two balls use fixed gateway wiring, irrespective of enrollment; relay comparisons use only witnessed, enrolled paths.",
            "scope": "Finite measured terminal-load entropy and its modular score use an empirical reference. The additional reversible weights at the forming contact implement the indicated site or enrolled-bond energy assignment. Relay ranges use supplied version counts. Identification with bulk vacuum modular energy, thermodynamic work, proper volume or curvature requires a same-source physical calibration."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        result = read(Path(folder), args.tables)
    if args.verify:
        require(result == json.loads(RESULT.read_text()), "Stored source-entropy result changed")
        print("Verified regional entropy, source work and return comparisons.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
