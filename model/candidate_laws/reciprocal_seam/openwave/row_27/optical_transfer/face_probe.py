"""Test whether a passive receiver can separate a source report from an independent pilot."""

import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import subprocess

import numpy as np

from ...receipts import matches
from ...row_26.instrumented_survey.aperture import (
    edge,
    enrolled_graph,
    mounted_rows,
    sides,
)
from ...row_26.signed_loop import DEFAULT, require
from .native import DEFAULT_COLLIDER, HERE, load_inputs
from .source_decoder import source_calibration


def face_extensions(archive, cut, survey):
    folder = archive / f"level202-r{cut}" / "material"
    row = mounted_rows(archive, cut)
    neighbours = enrolled_graph(row)
    keys = np.memmap(folder / "keys.u64", dtype="<u8", mode="r")
    flux = np.memmap(folder / "electric.i8", dtype="i1", mode="r", shape=(len(keys), 8))
    existing = {tuple(e) for e in survey["edges"]}
    left = survey["birth_pairs"][0]
    extensions = {}
    for name, start in (("forward", left), ("reverse", left[::-1])):
        a, b = start
        ring = []
        for _ in range(6):
            ring.append(a)
            peers = row(b)[0]
            a, b = b, peers[(peers.index(a) + 1) % 3]
            if [a, b] == start:
                break
        require(
            [a, b] == start and len(set(ring)) == len(ring) in (5, 6),
            "Birth seam rotation did not trace a physical face",
        )
        bonds = {edge(*pair) for pair in sides(ring)}
        missing = sorted((a, b) for a, b in bonds if b not in neighbours(a).values())
        require(len(missing) == 1, "Different enrollment on this physical face")
        extra = sorted(bonds - existing)
        require(missing[0] in extra, "Missing seam already in archived aperture")
        references = []
        for a, b in extra:
            if (a, b) in missing:
                references.append(0)  # Commissioned, initially blank electric pointer.
                continue

            def facing(u, v):
                return int(flux[np.searchsorted(keys, u), row(u)[0].index(v)])

            value = facing(a, b)
            require(
                value != -128 and value == -facing(b, a), "Missing facing reference"
            )
            references.append(value)
        extensions[name] = dict(
            faces=[ring],
            edges=extra,
            references=references,
            commissioned_seam=missing[0],
        )
    return extensions


def compare(panel, native, groups, reference_pilot, enrolled):
    """Read each pole's contribution from two appointments at the same outside station."""

    def read(trace):
        return [[Q(x) for x in line] for line in trace]

    blank = read(panel["0,0"]["sham"])
    base = read(panel["0,0"]["pilot"])
    pilot = [
        [x - y for x, y in zip(mark, sham, strict=True)]
        for mark, sham in zip(base, blank, strict=True)
    ]
    if enrolled:
        require(pilot == reference_pilot, "Lost original signed pilot")
    delta = {}
    for key, arms in panel.items():
        sham, mark = read(arms["sham"]), read(arms["pilot"])
        if enrolled:
            require(
                sham == read(native["backgrounds"][key][: len(sham)]),
                "Lost an archived background",
            )
        for t in range(len(blank)):
            require(
                all(
                    m - s == p
                    for m, s, p in zip(mark[t], sham[t], pilot[t], strict=True)
                ),
                "A source changed the separately identified pilot",
            )
        delta[key] = [s[0] - b[0] for s, b in zip(sham, blank, strict=True)]
    first, second = delta["1,0"], delta["0,1"]
    result = dict(
        distinct_sham_histories_at_receiver=len(set(map(tuple, delta.values()))),
        distinct_signed_pilots_across_nine_sources=1,
    )
    changes = [
        (t, k)
        for t in range(len(pilot))
        for k in range(len(pilot[t]))
        if pilot[t][k] != reference_pilot[t][k]
    ]
    if changes:
        t, k = changes[0]
        result["first_resolved_wiring_control"] = dict(
            appointment=t,
            station=native["stations"][k],
            archived_pilot=str(reference_pilot[t][k]),
            commissioned_pilot=str(pilot[t][k]),
        )
    if enrolled:
        require(
            all(v == 0 for v in first) and any(second),
            "Different archived access to the births",
        )
        return result

    require(changes, "The independent pilot failed the wiring control")
    # Calibrate on the blank and the two single-current pilots. Minimize the
    # worst inverse row sum, breaking ties by the earliest pair of reads.
    candidates = []
    for a, b in combinations(range(len(blank)), 2):
        det = first[a] * second[b] - first[b] * second[a]
        if det:
            gain = max(
                abs(second[b]) + abs(second[a]), abs(first[a]) + abs(first[b])
            ) / abs(det)
            candidates.append((gain, a, b, det))
    require(candidates, "This outside receiver cannot distinguish the two currents")
    gain, a, b, det = min(candidates)
    recovered = {}
    for key, d in delta.items():
        i = (second[b] * d[a] - second[a] * d[b]) / det
        j = (first[a] * d[b] - first[b] * d[a]) / det
        require(
            (i, j) == tuple(map(int, key.split(",")))
            and d
            == [
                i * left + j * right for left, right in zip(first, second, strict=True)
            ],
            "A held source outcome failed the calibrated decoder",
        )
        recovered[key] = i, j
    # Evaluate the ensemble only *after* identifying the fine outcomes by the
    # receiver's own records. Keep zero outcomes and the complete denominator.
    covariances = {}
    for name, weight in (
        ("ordinary", Q(6, 11)),
        ("held", Q(25, 44)),
        ("all_equal", Q(1)),
    ):
        law = {
            key: sum(
                p * Q(groups[g].get(key, 0), sum(groups[g].values()))
                for g, p in (("equal", weight), ("opposite", 1 - weight))
            )
            for key in delta
        }
        require(sum(law.values()) == 1, "Incomplete ordinary or held preparation")
        mean_i = sum(law[key] * i for key, (i, j) in recovered.items())
        mean_j = sum(law[key] * j for key, (i, j) in recovered.items())
        covariances[name] = str(
            sum(law[key] * i * j for key, (i, j) in recovered.items()) - mean_i * mean_j
        )
    result.update(
        appointments=[a, b],
        reference_tap=[str(blank[a][0]), str(blank[b][0])],
        current_templates=[[str(first[t]), str(second[t])] for t in (a, b)],
        sufficient_raw_tap_error_strictly_below=str(1 / (4 * gain)),
        covariance_in_elementary_charge_squared=covariances,
    )
    return result


def run(archive, collider):
    native, survey, digest = load_inputs()
    data = survey["archive"]
    arms = face_extensions(archive, 3000, data)
    require(
        arms == face_extensions(archive, 7904, data),
        "The cuts differ around the first birth",
    )
    groups = source_calibration(data)
    require(groups == native["source_counts"], "Changed birth weights")
    last = 12
    job = dict(
        extensions={"archived": dict(edges=[], faces=[], references=[]), **arms},
        last=last,
        reader_sha256=native["reader_sha256"],
        faces=data["faces"],
        edges=data["edges"],
        birth_indices=[data["edges"].index(e) for e in data["birth_pairs"]],
        pilot=survey["replay"]["native"]["signatures"][0],
        heads=native["head_edges"],
        field=data["archived_field"],
    )
    traces = json.loads(
        subprocess.check_output(
            ["node", str(HERE / "face_probe.mjs"), str(collider)],
            input=json.dumps(job).encode(),
        )
    )
    reference = [[Q(x) for x in row] for row in native["signed"][0][: last + 1]]
    readings = {
        name: compare(panel, native, groups, reference, name == "archived")
        for name, panel in traces.items()
    }
    stress = json.loads(
        (
            HERE.parents[1] / "row_26/instrumented_survey/ordinary-stress.json"
        ).read_text()
    )
    require(
        stress["source"] == data["owners"]
        and stress["manifests"]
        == {f"level202-r{r}": h for r, h in native["manifests"].items()},
        "The independent bond meter belongs to a different source",
    )
    bond_gain = Q(stress["ordinary_single_bond_contrast"])
    predicted = {}
    for name in arms:
        cov = readings[name]["covariance_in_elementary_charge_squared"]
        change = bond_gain * (Q(cov["held"]) - Q(cov["ordinary"]))
        require(
            change
            == Q(stress["paired_current_transfer"]["measured_material_energy_change"]),
            "The independently acquired bond-energy difference missed the passive forecast",
        )
        predicted[name] = str(change)
    return dict(
        release=native["release"],
        manifests=native["manifests"],
        native_sha256_lf=digest,
        collider_electric_reader_sha256=native["reader_sha256"],
        source_owners=data["owners"],
        birth_pairs=data["birth_pairs"],
        pilot_sender=native["stations"][0],
        decoder_receiver=native["stations"][0],
        facing_head=native["head_edges"][0],
        all_pilot_receivers=native["stations"],
        appointments_per_receiver=last + 1,
        commissioned_controls=arms,
        readings=readings,
        independent_material_gain=str(bond_gain),
        forecast_bond_energy_changes=predicted,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=DEFAULT)
    cli.add_argument("--collider", type=Path, default=DEFAULT_COLLIDER)
    action = cli.add_mutually_exclusive_group(required=True)
    action.add_argument("--write", action="store_true")
    action.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    report = run(args.archive, args.collider)
    path = HERE / "face-probe.json"
    if args.write:
        path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    else:
        require(
            matches(path, report),
            "Different source or optical records",
        )
    print(json.dumps(report["readings"], indent=2))
