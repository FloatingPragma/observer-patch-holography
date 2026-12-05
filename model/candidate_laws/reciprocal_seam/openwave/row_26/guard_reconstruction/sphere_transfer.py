"""Compare the full settled-sphere bond meter with the Level 202 six-owner source."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from struct import unpack_from

import numpy as np

from ...receipts import matches
from ....electric import repair_terms
from ..causal_stationarity.shared_birth_diamond import mounted_rows, MANIFESTS
from ..four_routes.guards import SHARED, census, coarse_rule
from ..signed_loop import DEFAULT, require
from .charge_reference import compensated_reference, mean_charge
from .work import KAPPA, REFINEMENTS, resident_spectrum, meters

HERE = Path(__file__).resolve().parent
SMALL = {
    "level1": "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
    "level2": "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
}
TARGET = (1597173349, 1597173351, 1597173357, 1597173354, 1597173365, 1597173370)


def small_rows(archive, name):
    folder = archive / name
    raw = (folder / "manifest.json").read_bytes()
    m = json.loads(raw)
    require(
        sha256(raw).hexdigest() == SMALL[name]
        and m["closure_certified"]
        and m["reporting_owners"] == m["owners"]
        and m["journal_scope"] == "all native observers through closure",
        "Different whole-sphere release",
    )
    arrays = {}
    for file, dtype, width in [("neighbors.u32", "<u4", 3), ("rows.u8", "u1", 48)]:
        data = (folder / "material" / file).read_bytes()
        require(
            sha256(data).hexdigest() == m["files"][f"{name}/material/{file}"]["sha256"],
            "Small-sphere material receipt changed",
        )
        arrays[file] = np.frombuffer(data, dtype=dtype).reshape(m["owners"], width)

    def row(x):
        return tuple(map(int, arrays["neighbors.u32"][x])), arrays["rows.u8"][x]

    return range(m["owners"]), row


def services(row):
    @cache
    def at(x):
        peers, rec = row(x)
        require(rec[47] == 1, "Incomplete observer")
        found = {}
        for k, y in enumerate(peers):
            yp, yr = row(y)
            back = yp.index(x)
            rank = unpack_from("<H", rec, 8 + 2 * k)[0]
            votes = (int(rec[7]) >> k) & (int(yr[7]) >> back) & 1
            require(
                rank == unpack_from("<H", yr, 8 + 2 * back)[0]
                and bool(rank) == bool(votes),
                "The two facing bookings disagree",
            )
            if rank:
                found[y] = rank
        return found

    return at


def booking(roles):
    hub, left, shared, next_hub, right, private = roles
    return [
        (hub, private),
        (hub, shared),
        (hub, left),
        (next_hub, shared),
        (next_hub, right),
    ]


def is_source(roles, at):
    schedule = booking(roles)
    if len(set(roles)) != 6:
        return False
    ranks = [at(x)[y] for x, y in schedule]
    if not (ranks[0] < ranks[1] < ranks[2] and ranks[1] < ranks[3] < ranks[4]):
        return False
    visited = set()
    todo = [schedule[2], schedule[4]]
    while todo:
        x, y = todo.pop()
        bond = tuple(sorted((x, y)))
        if bond in visited:
            continue
        visited.add(bond)
        if len(visited) > 5:
            return False
        for u in (x, y):
            todo.extend((u, v) for v, rank in at(u).items() if rank < at(x)[y])
    return visited == {tuple(sorted(e)) for e in schedule}


def find_sources(owners, at):
    for hub in owners:
        if len(at(hub)) != 3:
            continue
        private, shared, left = sorted(at(hub), key=at(hub).get)
        for next_hub in sorted(at(shared).keys() - {hub}):
            for right in sorted(at(next_hub).keys() - {shared}):
                roles = (hub, left, shared, next_hub, right, private)
                if is_source(roles, at):
                    yield roles


def source_readings(roles, at):
    schedule = booking(roles)
    menu, words = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    owners = menu["owners"]
    require(
        menu["agreement_given_both"] == "6/11" and menu["both_birth_weight"] == 132,
        "Different birth book",
    )
    incident = {tuple(sorted((x, y))) for x in owners for y in at(x)}
    # Orient the five primary readers at the role specified by the calibration.
    bonds = schedule + sorted(incident - {tuple(sorted(e)) for e in schedule})
    groups = {"ordinary": {}, "held": {}, "equal_singles": {}, "opposite_singles": {}}
    sign_totals = Counter()
    for signs, weight in words.values():
        sign_totals[signs[0] == signs[1]] += weight
    for word, (signs, weight) in words.items():
        equal = signs[0] == signs[1]
        groups["ordinary"][word] = Q(weight, 132)
        groups["held"][word] = (Q(25, 44) if equal else Q(19, 44)) * Q(
            weight, sign_totals[equal]
        )
        if all(word[owners.index(g)] == 1 for g in (roles[2], roles[5])):
            groups["equal_singles" if equal else "opposite_singles"][word] = weight
    spectra = {w: resident_spectrum(w, owners, bonds, schedule=schedule) for w in words}

    def read(weights):
        weights = {w: Q(p, sum(weights.values())) for w, p in weights.items()}
        energies = []
        bond_laws = []
        for k in range(len(bonds)):
            law = [
                sum(p * spectra[w][k][v] for w, p in weights.items()) for v in range(4)
            ]
            load, odd = meters(law, 1)
            energies.append(KAPPA * load + odd)
            bond_laws.append(law)
        local = [
            [
                sum(
                    p * Q(stock in REFINEMENTS[w[k]], len(REFINEMENTS[w[k]]))
                    for w, p in weights.items()
                )
                for stock in range(7)
            ]
            for k in range(6)
        ]
        joint = Counter()
        for w, p in weights.items():
            currents = []
            for e in (schedule[2], schedule[4]):
                # On these openings the first two guard services and the intervening
                # guard service are quiet, so both enrolled births read their opening loads.
                x, y = (w[owners.index(v)] for v in e)
                require(
                    {x, y} == {0, 2},
                    "An earlier service changed the enrolled birth input",
                )
                currents.append(
                    [
                        (Q(t.flux, 3), Q(t.amplitude) ** 2)
                        for t in repair_terms(REFINEMENTS[x][0], REFINEMENTS[y][0])
                    ]
                )
            for (i, pi), (j, pj) in product(*currents):
                joint[i, j] += p * pi * pj
        require(
            sum(joint.values()) == 1
            and all(sum(q * v[k] for v, q in joint.items()) == 0 for k in (0, 1)),
            "Changed normalization or current orientation",
        )
        return energies, local, sum(i * j * q for (i, j), q in joint.items()), bond_laws

    arms = {key: read(val) for key, val in groups.items()}
    ordinary, held, equal, opposite = (arms[g] for g in groups)
    delta = [b - a for a, b in zip(ordinary[0], held[0], strict=True)]
    require(
        equal[0] == opposite[0] and equal[1] == opposite[1] and equal[3] == opposite[3],
        "Matched-marginal control leaked",
    )
    require(
        [panel[2] for panel in (ordinary, held, equal, opposite)]
        == [Q(1, 44), Q(3, 88), Q(1, 4), -Q(1, 4)],
        "Different transported signs",
    )
    shared = roles[2]
    gain = Q(KAPPA) + Q(1, 10)
    contrast = Q(25, 44) - Q(6, 11)
    require(
        all(
            d == (contrast * gain / 6 if shared in bond else 0)
            for bond, d in zip(bonds, delta, strict=True)
        ),
        "Failed per-seam transfer forecast",
    )
    return dict(
        roles=roles,
        primary_service_ranks=[at(x)[y] for x, y in schedule],
        total_incident_bonds=len(bonds),
        ordinary_to_held_bond_increments=[
            [e, str(d)] for e, d in zip(bonds, delta, strict=True)
        ],
        material_energy_change=str(sum(delta)),
        ordinary_to_held_source_charge_change_thirds=str(
            mean_charge(words, Q(25, 44)) - mean_charge(words, Q(6, 11))
        ),
        charge_matched_reference=compensated_reference(
            roles, at, schedule, owners, bonds
        ),
        shared_guard_seams=len(at(shared)),
        energy_slope_per_unit_agreement=str(sum(delta) / contrast),
        agreement_only_current_covariance=list(map(str, (opposite[2], equal[2]))),
        agreement_only_energy_change="0",
        single_owner_input_marginals_match=True,
        all_four_energy_detector_outcome_probabilities_match_per_bond=True,
    )


def acquire(archive):
    small = {}
    for name in SMALL:
        owners, row = small_rows(archive, name)
        at = services(row)
        candidates = list(find_sources(owners, at))
        count = sum(len(at(x)) for x in owners) // 2
        small[name] = dict(owners=len(owners), enrolled_bonds=count, sources=[])
        for roles in candidates:
            stamps = source_readings(roles, at)
            # On this commissioned replica every stock outside the six owners is an
            # upper single. For a nonincident bond the two stocks coincide on each
            # branch and exchange has eigenvalue +1, including its electric pointer.
            stamps["other_bonds_with_zero_material_contrast"] = (
                count - stamps["total_incident_bonds"]
            )
            small[name]["sources"].append(stamps)
    target = None
    for cut in (3000, 7904):
        at = services(mounted_rows(archive, cut))
        require(
            is_source(TARGET, at) and booking(TARGET) == list(SHARED),
            "Lost registered target booking",
        )
        observed = source_readings(TARGET, at)
        if target is not None:
            require(observed == target, "Two mounted Level 202 cuts disagree")
        target = observed
    independent = json.loads(
        (HERE.parent / "instrumented_survey/ordinary-stress.json").read_text()
    )
    require(
        target["material_energy_change"]
        == independent["paired_current_transfer"]["measured_material_energy_change"],
        "Level 202 bond replay disagrees with the independent energy acquisition",
    )
    return dict(
        release="20261203-electric-seams-v1",
        manifests={**SMALL, **MANIFESTS},
        small_spheres=small,
        level202=target,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=DEFAULT)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = acquire(args.archive)
    file = HERE / "sphere-transfer.json"
    if args.write:
        file.write_text(json.dumps(out, indent=2) + "\n")
    else:
        require(
            matches(file, out),
            "Whole-sphere comparison differs from the deposited receipt",
        )
    print(
        "Small-sphere material energy differences:",
        [
            (s["roles"], s["material_energy_change"])
            for s in out["small_spheres"]["level2"]["sources"]
        ],
    )
    print(
        "Level 202:",
        out["level202"]["material_energy_change"],
        "; sign-only control:",
        out["level202"]["agreement_only_energy_change"],
    )
