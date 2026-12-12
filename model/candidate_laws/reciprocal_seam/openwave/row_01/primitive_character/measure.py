"""Return frequencies for strict products with the partner reports pooled."""

from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
import subprocess

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_01.order_stabilizer import (
    measure as apparatus,
)

HERE = Path(__file__).resolve().parent
ANGLE = 2 * np.pi / 3
close = apparatus.close
check = apparatus.require
save = apparatus.saved


def words(ports, n):
    """Rightmost factor acts first. Digits index pulses in chronological order."""
    turns = apparatus.I2[None]
    for _ in range(n):
        turns = (ports[None, :] @ turns[:, None]).reshape(-1, 2, 2)
    return turns


def report(groups, forward, reverse, turn=apparatus.I2, **kwargs):
    # Every coin term retained. The two heralds are verified equiprobable.
    by_partner = np.stack(
        [apparatus.read(groups[h], turn, forward, reverse, **kwargs) for h in (4, 5)]
    )
    return by_partner.mean(axis=0), by_partner


def character(groups, fw, bw):
    generators, gates, _ = apparatus.pulses()
    ports = gates[1::2]
    trials = words(ports, 4)
    pooled, addressed = report(groups, fw, bw, trials)
    # Predictions independently of the path calculation.
    close(pooled, 0.5 + np.trace(trials, axis1=1, axis2=2).real / 4)
    close(np.linalg.det(trials), np.exp(-1j * ANGLE))
    parent = abs(1 + np.linalg.det(trials)) ** 2 / 4
    close(parent, 0.25)
    close(report(groups, fw, bw, trials, marker=True)[0], 0.5)
    fixed = np.arange(12) * sum(12**k for k in range(4))
    close(np.flatnonzero(np.isclose(pooled, pooled.min(), atol=1e-12, rtol=0)), fixed)
    close(pooled[fixed], (1 + parent[fixed]) / 2)
    close(
        report(groups, fw, bw, np.linalg.matrix_power(gates[::2], 4))[1],
        addressed[:, fixed],
    )
    # The physical port at the gateway need not be a charge eigenaxis.
    repeated = dict(
        by_partner_4_then_5=save(addressed[:, fixed].T),
        pooled=save(pooled[fixed][0]),
        parent=save(parent[0]),
    )
    bins = sorted(Counter(np.round(pooled, 10)).items())
    t = np.pi / 12
    runner_up = (
        0.5 + (np.cos(3 * t) * np.cos(t) - np.sin(3 * t) * np.sin(t) / np.sqrt(5)) / 4
    )
    close(np.sort(pooled)[12:252], runner_up)
    check(bins[1][1] == 240, "unexpected runner-up multiplicity")
    # Antipodes from the material projectors, with no electric axis.
    opposite = np.argmin(
        np.linalg.norm(
            generators[:, None] + generators[None, :] + apparatus.I2, axis=(2, 3)
        ),
        axis=1,
    )
    close(generators + generators[opposite] + apparatus.I2, 0)
    patterns = {}
    for count in range(5):
        indices = sum(
            12**i * (opposite if i < count else np.arange(12)) for i in range(4)
        )
        close(pooled[indices], 0.5 + 0.25 * np.cos((2 - count) * np.pi / 6))
        patterns[str(count)] = save(pooled[indices[0]])
        extend = trials[indices] @ ports @ ports
        close(report(groups, fw, bw, extend)[0], 0.5)
    return dict(
        words=len(trials),
        fixed=repeated,
        minima=bins[0][1],
        next_brightness=save(runner_up),
        next_count=bins[1][1],
        gap=save(runner_up - 0.625),
        antipodes=opposite.tolist(),
        opposite_count=patterns,
        six_pulse_antipodal_return=0.5,
        copied_return=0.5,
    ), trials


def compare(groups, parent, actual, trials):
    check(parent != 0, "zero calibration")
    close(sum(actual), parent)
    patterns = dict(
        registered=actual,
        reversed=actual[::-1],
        quarters=parent * np.array([0.25, 0.75]),
        halves=parent * np.array([0.5, 0.5]),
        integer_alias=parent * np.array([-3.0, 4.0]),
    )
    gain = ANGLE / parent
    reports = {}
    baseline = report(groups, actual, -actual, trials)[1]
    for label, fw in patterns.items():
        material = report(groups, fw, -fw, trials)[1]
        close(material, baseline)
        pooled, detected = report(groups, fw, -fw, phase=gain)
        close(
            pooled, 0.5 + 0.25 * np.cos(ANGLE * (fw[0] / parent - fw[1] / parent) / 2)
        )
        # Check every setting against both individual product readings.
        matches = np.flatnonzero(
            np.all(abs(material - detected[:, None]) < 2e-12, axis=0)
        )
        reports[label] = dict(
            outward=save(fw),
            pooled=save(pooled),
            by_partner_4_then_5=save(detected),
            matching_words_both_reports=len(matches),
        )
    close(reports["registered"]["pooled"], 0.625)
    close(reports["integer_alias"]["pooled"], 0.625)
    return dict(
        angle_per_raw_unit=save(gain),
        parent_return=save(abs(1 + np.exp(1j * gain * parent)) ** 2 / 4),
        comparisons=reports,
    )


def run(ldc):
    receipt = json.loads((apparatus.HERE / "readings.json").read_text())
    check(apparatus.replay(ldc) == receipt, "independent source replay")
    source = receipt["source"]
    edge = source["gates"][1]["edge"]
    parent = json.loads(
        subprocess.check_output(["node", HERE / "parent.mjs", ldc, *map(str, edge)])
    )
    calibration = parent["away"]["changeThirds"]
    check(calibration == -parent["back"]["changeThirds"], "parent inverse")
    groups, fw, bw = apparatus.branches(source)
    material, trials = character(groups, fw, bw)
    electric = compare(groups, calibration, fw, trials)
    return dict(
        manifest_sha256=receipt["manifest_sha256"],
        parent=parent,
        material=material,
        link=electric,
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument(
        "--ldc", type=Path, default=apparatus.RER.parent / "large-defect-collider"
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(args.ldc), indent=2, allow_nan=False) + "\n"
    path = HERE / "returns.json"
    if args.write:
        path.write_text(data)
    else:
        check(data == path.read_text(), "return record differs")
    print(data)
