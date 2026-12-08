"""Group energy of three actual charged birth pairs, under independent reversible exchanges."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RER = next(
    parent for parent in HERE.parents if (parent / "model/executable_model").is_dir()
)
sys.path.insert(0, str(RER))
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term

LAW = RER / "model/candidate_laws/reciprocal_seam"
EXAMPLES = LAW / "openwave/flux_settling_20261203/small_slice_leptons"
RELEASE = "20261203-electric-seams-v1"
ARCHIVE = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
)
LOAD = (0, 1, 1, 1, 1, 1, 2)
MASKS = tuple(product((0, 1), repeat=3))
COPIES = 2**17
SEED = 202612082231


def fetch(radius):
    run = f"level202-r{radius}"
    local = EXAMPLES / f"{run}.json"
    source = json.loads(local.read_bytes())
    receipt = source["faces"]["examples"]["lower_z"]
    folder = ARCHIVE / run
    raw = (folder / "manifest.json").read_bytes()
    registry = json.loads(raw)
    digest = sha256(raw).hexdigest()
    assert digest == source["registry_sha256"]
    columns = {}
    for name, file, dtype, width in [
        ("keys", "keys.u64", "<u8", 1),
        ("core", "core-mask.u8", "u1", 1),
        ("graph", "neighbors.u32", "<u4", 3),
        ("back", "reverse.u8", "u1", 3),
        ("material", "rows.u8", "u1", 48),
        ("electric", "electric.i8", "i1", 8),
    ]:
        path = folder / "material" / file
        assert (
            registry["files"][f"{run}/material/{file}"]["sha256"]
            == source["source_hashes"][file]
        )
        columns[name] = np.memmap(
            path, dtype, mode="r", shape=(registry["owners"], width)
        )
    base = int(source["address_base"])
    owners = [int(k) - base for pair in receipt["strict_oriented_edges"] for k in pair]
    keys = columns["keys"][:, 0]
    stations = keys.searchsorted(np.asarray(owners, dtype=keys.dtype)).tolist()
    assert keys[stations].tolist() == owners and len(set(stations)) == 6
    graph, back, record, electric = (
        columns[q] for q in ("graph", "back", "material", "electric")
    )
    edges = {}
    for a in stations:
        for s in range(3):
            b = int(graph[a, s])
            if record[a, 4 + s] >> 4 == 3:
                continue
            t = int(back[a, s])
            assert graph[b, t] == a and back[b, t] == s and record[b, 4 + t] >> 4 != 3
            f, opposite = int(electric[a, s]), int(electric[b, t])
            assert f != -128 and f == -opposite
            e = tuple(sorted((a, b)))
            edges[e] = f if a < b else -f
    homes = sorted({u for e in edges for u in e})
    assert all(columns["core"][h] for h in homes)
    source_words = {}
    for u in homes:
        load, charge = int(record[u, 1]), int(electric[u, 6])
        labels = [
            i for i, q in enumerate(CHARGE_THIRDS) if q == charge and LOAD[i] == load
        ]
        assert len(labels) == 1 or set(labels) == {1, 2, 3}
        source_words[u] = labels[
            0
        ]  # Colour alternatives agree against all incident weak stocks.
    for j in range(3):
        a, b = stations[2 * j : 2 * j + 2]
        s = graph[a].tolist().index(b)
        assert record[a, 4 + s] >> 4 == 1 and {source_words[a], source_words[b]} == {
            4,
            5,
        }
        assert (
            int(electric[a, s])
            == receipt["signed_strict_readings"][j]["primary_flux_thirds"]
        )
    bounded = sha256()
    for u in homes:
        for block in columns.values():
            bounded.update(block[u].tobytes())
    provenance = dict(
        run=run,
        source_table_sha256=sha256(local.read_bytes()).hexdigest(),
        manifest_sha256=digest,
        incident_archive_rows_sha256=bounded.hexdigest(),
        face_id=receipt["face_id"],
        birth_ends_in_face_order=owners,
    )
    return stations, edges, source_words, provenance


def change(stocks, fields, a, b):
    e = tuple(sorted((a, b)))
    sign = 1 if a < b else -1
    term = swap_term(stocks[a], stocks[b], sign * fields[e])
    assert (
        term.flux - term.prior_flux
        == CHARGE_THIRDS[term.left] - CHARGE_THIRDS[stocks[a]]
    )
    assert CHARGE_THIRDS[term.left] + CHARGE_THIRDS[term.right] == -3
    stocks[a], stocks[b], fields[e] = term.left, term.right, sign * term.flux


def prepare(stations, edges, source, mask):
    stocks, fields = source.copy(), edges.copy()
    booked = []
    for j, direction in enumerate(mask):
        a, b = stations[2 * j : 2 * j + 2]
        if (stocks[a] == 5) != bool(direction):
            change(stocks, fields, a, b)
            booked.append((a, b))
    return stocks, fields, booked


def panel(stations, edges, source, mask):
    stocks, fields, booked = prepare(stations, edges, source, mask)
    odd, fixed = {}, F(0)
    for (a, b), f in fields.items():
        swapped = swap_term(stocks[a], stocks[b], f)
        same = (swapped.left, swapped.right, swapped.flux) == (stocks[a], stocks[b], f)
        odd[a, b] = F(int(not same), 2)
        fixed += 8 * (LOAD[stocks[a]] - LOAD[stocks[b]]) ** 2
    output = dict(
        contact=fixed + sum(odd.values()),
        field=F(sum(v * v for v in fields.values()), 18),
        fixed=fixed,
        odd=odd,
        booked=len(booked),
    )
    for a, b in reversed(booked):
        change(stocks, fields, a, b)
    assert stocks == source and fields == edges
    return output


def coherent_operator(stations, edges, stocks, panels):
    # The code stores the orientation, its recorded current on the original
    # birth seam, and a fixed spectator word. Compare every matrix entry.
    sites = sorted(stocks)
    bonds = sorted(edges)

    def word(labels, fields):
        return tuple(labels[u] for u in sites) + tuple(fields[b] for b in bonds)

    basis = {word(*prepare(stations, edges, stocks, m)[:2]): m for m in MASKS}
    assert len(basis) == 8
    source_bonds = {tuple(sorted(stations[2 * j : 2 * j + 2])): j for j in range(3)}
    joint = {}
    for m in MASKS:
        labels, fields, _ = prepare(stations, edges, stocks, m)
        observed = {n: F(0) for n in MASKS}
        predicted = {n: F(0) for n in MASKS}
        for a, b in bonds:
            flux = fields[a, b]
            term = swap_term(labels[a], labels[b], flux)
            ls, fs = labels.copy(), fields.copy()
            ls[a], ls[b], fs[a, b] = term.left, term.right, term.flux
            out = basis.get(word(ls, fs))
            if out is not None:
                assert term.amplitude == 1
                observed[out] -= F(1, 2)
            observed[m] += F(1, 2) + 8 * (LOAD[labels[a]] - LOAD[labels[b]]) ** 2
        predicted[m] = panels[m]["contact"]
        for j in source_bonds.values():
            flip = tuple((1 - bit if k == j else bit) for k, bit in enumerate(m))
            predicted[flip] = -F(1, 2)
        assert predicted == observed
        joint[m] = observed
    left, right = (0, 0, 0), (0, 1, 0)
    baseline = (joint[left][left] + joint[right][right]) / 2
    # Opposite controlled phases at the middle birth. Record a source-label
    # sign on that matched superposition; both terms have identical weight.
    overlap = (joint[left][right] + joint[right][left]) / 2
    even, odd = baseline + overlap, baseline - overlap
    assert odd - even == 1
    field = (panels[left]["field"] + panels[right]["field"]) / 2
    return dict(
        orientation_states=len(basis),
        checked_material_matrix_entries=64,
        checked_field_levels=8,
        offdiagonal_per_allowed_birth_flip="-1/2",
        coherent_control_masks=["000", "010"],
        even_contact_energy=str(even),
        odd_contact_energy=str(odd),
        incoherent_contact_energy=str(baseline),
        same_field_energy=str(field),
        phase_odd_minus_even_contact=str(odd - even),
        odd_click_probability_middle_birth=dict(even=0, incoherent="1/2", odd=1),
    )


def observe(radius):
    stations, edges, stocks, data = fetch(radius)
    panels = {mask: panel(stations, edges, stocks, mask) for mask in MASKS}

    def item(mask):
        return "".join(map(str, mask))

    data["energies"] = {
        item(m): {k: str(p[k]) for k in ("contact", "field")} for m, p in panels.items()
    }
    data["coherent_block"] = coherent_operator(stations, edges, stocks, panels)
    data["three_flip_forecast"] = {}
    for meter in ("contact", "field"):
        forecast = sum(
            (-1) ** sum(m) * p[meter] for m, p in panels.items() if sum(m) < 3
        )
        assert forecast == panels[1, 1, 1][meter]
        data["three_flip_forecast"][meter] = str(forecast)
    aligned = [(0, 0, 0), (1, 1, 1)]
    reversed_middle = [(0, 1, 0), (1, 0, 1)]

    def diff(k):
        return (
            sum(panels[m][k] for m in aligned) / 2
            - sum(panels[m][k] for m in reversed_middle) / 2
        )

    pairs = [tuple(stations[i : i + 2]) for i in range(0, 6, 2)]
    sensitivity = [
        tuple(sorted((stations[1], stations[2]))),
        tuple(sorted((stations[3], stations[4]))),
    ]
    forecast = F(sum(e in edges for e in sensitivity), 2)
    assert diff("contact") == forecast and diff("field") == diff("booked") == 0
    assert (
        len(
            set(
                sum(panels[m]["odd"][tuple(sorted(pair))] for pair in pairs)
                for m in MASKS
            )
        )
        == 1
    )
    rng = np.random.default_rng(SEED + radius)
    counts = {}
    for m in aligned + reversed_middle:
        p = panels[m]
        counts[item(m)] = [
            int(rng.binomial(COPIES, float(p["odd"][e]))) for e in sorted(edges)
        ]
    observed = (
        sum(sum(counts[item(m)]) for m in aligned)
        - sum(sum(counts[item(m)]) for m in reversed_middle)
    ) / (2 * COPIES)
    # Each portfolio comprises exactly two equal replica banks per bond.
    # One independent Bernoulli trial has coefficient +/- 1/(2*COPIES).
    bound = sqrt(len(edges) * log(2 * 3 / 0.01) / (2 * COPIES))
    assert abs(observed - float(forecast)) <= bound and abs(observed) > bound
    data["portfolio"] = dict(
        aligned=[item(m) for m in aligned],
        middle_reversed=[item(m) for m in reversed_middle],
        enrolled_incident_bonds=len(edges),
        tested_interpair_connectors=len(sensitivity),
        enrolled_tested_connectors=sum(e in edges for e in sensitivity),
        mean_contact_aligned=str(sum(panels[m]["contact"] for m in aligned) / 2),
        mean_contact_middle_reversed=str(
            sum(panels[m]["contact"] for m in reversed_middle) / 2
        ),
        forecast_contact_difference=str(forecast),
        meter_difference_from_kernel=str(diff("contact")),
        field_difference=str(diff("field")),
        mean_booked_swaps_difference=str(diff("booked")),
        copies_per_setting_per_bond=COPIES,
        odd_counts_per_sorted_archive_row_pair=counts,
        sampled_contact_difference=observed,
        simultaneous_99_interval=[observed - bound, observed + bound],
    )
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = dict(
        release=RELEASE, cuts=[observe(n) for n in (2582, 3000, 7904)], seed=SEED
    )
    path = HERE / "readings.json"
    if args.verify:
        assert result == json.loads(path.read_bytes())
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")
    print(
        [
            (
                r["run"],
                r["portfolio"]["forecast_contact_difference"],
                r["portfolio"]["sampled_contact_difference"],
                r["portfolio"]["simultaneous_99_interval"],
            )
            for r in result["cuts"]
        ]
    )
