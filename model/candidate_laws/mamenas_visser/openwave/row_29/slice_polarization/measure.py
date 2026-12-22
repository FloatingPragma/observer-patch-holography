"""Measure remote responses to real tilts and circular inputs on level-202 apertures."""

import argparse
from collections import Counter, namedtuple
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.reference import X, operators
from ...observer_metrology.field import live

HERE = Path(__file__).resolve().parent
TAPE = HERE.parents[1] / "row_11" / "long_slice" / "wide_trajectory.npz"
DONORS = HERE.parents[1] / "row_11" / "level202_slice" / "records.json.gz"
SEEDS = (2026125401, 2026125417)
TOPOLOGY = tuple(
    tuple(q if p == a else a for a, q in law.LABELLING if p in (a, q))
    for p in range(12)
)
TILTS = tuple(t for a in live.AMPLITUDES for t in (-a, a))
TOL = 1e-12
I3 = np.eye(3)
PORT_VECTORS, CONJUGATE_VECTORS = law.port_vectors()
SITE = namedtuple("Site", "owner port")
APERTURE = namedtuple("Aperture", "source relay_a relay_b remote_a remote_b")


@cache
def turn(a, b):
    if b < a:
        a, b = b, a
    matrix = operators(a.port, b.port, 1)[0][:3, :3]
    assert np.max(abs(matrix.imag)) < TOL
    return matrix.real


def silent(a, b):
    first = np.array_equal(PORT_VECTORS[a.port], -PORT_VECTORS[b.port])
    assert first == np.array_equal(
        CONJUGATE_VECTORS[a.port], -CONJUGATE_VECTORS[b.port]
    )
    return first


def audit_gateways(cfg, geometry, gateway, level, owners, booking):
    @cache
    def links(owner):
        offers = []
        for p in geometry(owner):
            source = SITE(owner, p)
            slot, other, back = gateway(source)
            assert gateway(other) == (back, source, slot)
            offers.append((source, other, slot, silent(source, other)))
        return offers

    def degrees(core):
        counts = Counter(
            sum(not off for _, _, _, off in links(owner)) for owner in core
        )
        return dict(sorted(counts.items()))

    frozen = json.loads(gzip.decompress(DONORS.read_bytes()))
    regions = []
    for donor in frozen["windows"]:
        root = int(donor["source"])
        core = sim.neighborhood(cfg, level, root, 16)
        partners = {
            other.owner
            for owner in core
            for _, other, _, off in links(owner)
            if not off and other.owner not in core
        }
        regions.append(
            {
                "root_face": donor["root_face"],
                "centre": str(root),
                "owners": len(core),
                "material_gateway_degree": degrees(core),
                "degree_of_boundary_partners": degrees(partners),
            }
        )

    seen = set()
    negative_silent_banks = 0
    for i, owner in enumerate(owners):
        for source, other, slot, off in links(owner):
            edge = tuple(sorted((source, other)))
            if off and edge not in seen:
                seen.add(edge)
                negative_silent_banks += int(np.count_nonzero(booking[:, i, 30 + slot]))
                for count in (0, 1, 2, 3, 8):
                    np.testing.assert_array_equal(
                        sim.rotation(edge[0].port, edge[1].port, count), np.eye(6)
                    )
    return {
        "donor_receipt_sha256": sha256(DONORS.read_bytes()).hexdigest(),
        "regions": regions,
        "unique_silent_links_incident_to_trajectory_core": len(seen),
        "silent_link_banks_with_negative_signs": negative_silent_banks,
    }


def tape_data(protocol):
    cfg = sim.read_protocol(protocol)
    with np.load(TAPE, allow_pickle=False) as data:
        meta = json.loads(str(data["metadata"]))
        owners = tuple(map(int, data["owners"]))
        words, booking, clicks = data["words"], data["sign_banks"], data["click_words"]
    level = meta["level"]
    assert (level, meta["radius"], meta["sweeps"], meta["arm"]) == (
        202,
        16,
        48,
        "native",
    )
    where = {c: i for i, c in enumerate(owners)}
    geometry = sim.certified_gateways(cfg, level)
    addressed = sim.wide_draws(level)

    @cache
    def gateway(site):
        slot = geometry(site.owner).index(site.port)
        other, back = peer(cfg, level, site.owner, slot)
        return slot, SITE(other, geometry(other)[back]), back

    def sector_zero(site):
        return site.owner in where and not (
            (int(words[where[site.owner]]) >> site.port) & 1
        )

    @cache
    def stock(site):
        owner, p = site
        ix = where[owner]
        assert sector_zero(site)
        ray = X.astype(complex)
        for tick, records in enumerate(booking[:, ix]):
            order = range(30) if tick % 2 == 0 else reversed(range(30))
            for i in order:
                a, b = law.LABELLING[i]
                if p in (a, b):
                    ray = sim.rotation(a, b, int(records[i]).bit_count()) @ ray
            if p in geometry(owner):
                j, other, back = gateway(site)
                if other.owner in where:
                    assert (
                        records[30 + j] == booking[tick, where[other.owner], 30 + back]
                    )
                left, right = sorted((site, other))
                ray = (
                    sim.rotation(
                        left.port, right.port, int(records[30 + j]).bit_count()
                    )
                    @ ray
                )
        assert np.max(abs(ray[3:])) < TOL and np.max(abs(ray.imag)) < TOL
        assert abs(np.vdot(ray, ray) - 1) < TOL
        thresholds = addressed(47, sim.READER, 0, (owner,), 24).reshape(2, 12)[:, p]
        np.testing.assert_array_equal(
            thresholds < 1 - abs(ray[0]) ** 2, (clicks[-1, ix] >> p) & 1
        )
        return ray[:3].real

    apertures = []
    offered = 0
    for owner in sorted(owners):
        for p in range(12):
            source = SITE(owner, p)
            for q, r in combinations(
                sorted(set(TOPOLOGY[p]) & set(geometry(owner))), 2
            ):
                a, b = SITE(owner, q), SITE(owner, r)
                _, d, _ = gateway(a)
                _, e, _ = gateway(b)
                assert d.owner != e.owner
                aperture = APERTURE(source, a, b, d, e)
                offered += 1
                if all(map(sector_zero, aperture)):
                    apertures.append(aperture)
    return (
        apertures,
        offered,
        stock,
        len(owners),
        audit_gateways(cfg, geometry, gateway, level, owners, booking),
    )


def frame(z):
    z = live.normalized(z)
    e = I3[np.argmin(abs(z))]
    x = live.normalized(e - (e @ z) * z)
    return x, np.cross(z, x), z


def circular(axis):
    _, rays = np.linalg.eigh(1j * law.hat(axis))
    return rays[:, 0], rays[:, 2]


def apparatus(aperture, stock, arm="native"):
    s, a, b, d, e = aperture
    z, h, k, u, v = map(stock, aperture)
    g, j, m, n = (
        [I3] * 4 if arm == "pinch" else [turn(s, a), turn(s, b), turn(a, d), turn(b, e)]
    )
    first = (I3, g)
    second = (I3, j)
    relay = np.empty((2,) * 6)
    end = {
        (r, t): live.joint_bits(
            (live.dark(u, m @ u) if r else 0.0, live.dark(v, n @ v) if t else 0.0)
        )
        for r, t in product(range(2), repeat=2)
    }
    for i, k0 in product(range(2), repeat=2):
        p = live.dark(first[i] @ h, u) / 2
        q = live.dark(second[k0] @ k, v) / 2
        choices = live.joint_bits((p, q))
        for r, t in product(range(2), repeat=2):
            relay[i, k0, r, t] = choices[r, t] * end[r, t]

    def detection(source):
        a_ini = live.yes_no(live.dark(source, h) / 2)
        weight = np.stack(
            [
                a_ini[i]
                * live.yes_no(
                    0.0
                    if arm == "second_contact_parked"
                    else live.dark(first[i] @ source, k) / 2
                )
                for i in range(2)
            ]
        )
        return weight[..., None, None, None, None] * relay

    return frame(z), detection


def click_rates(table):
    return np.array([table[..., 1, :].sum(), table[..., :, 1].sum()])


def tilt_summary(axes, detection, rng=None):
    x, y, z = axes
    directions = {"x": x, "y": y, "held": 0.6 * x + 0.8 * y}
    tapes, rates = {}, {}
    for name, direction in directions.items():
        for t in TILTS:
            table = detection(live.normalized(z + t * direction))
            assert abs(table.sum() - 1) < TOL
            if rng is None:
                rates[name, t] = click_rates(table)
            else:
                counts = live.draw(rng, table)
                tapes[f"{name}/{t:+}"] = counts.tolist()
                rates[name, t] = click_rates(counts) / live.STARTS
    gains = {name: live.signed_gain(rates, name) for name in directions}
    matrix = np.column_stack([gains[name] for name in ("x", "y")])
    model = {
        "gain": matrix.tolist(),
        "singular_values": np.linalg.svd(matrix, compute_uv=False).tolist(),
        "held_residual": (gains["held"] - matrix @ [0.6, 0.8]).tolist(),
    }
    if rng is None:
        assert max(abs(gains["held"] - matrix @ [0.6, 0.8])) < TOL
        return model
    report = live.response_matrix(gains)
    return {
        **model,
        "determinant_interval_99": report["determinant_interval"],
        "counts": tapes,
    }


def signed_spin_law(aperture, axis, source, stock, exchange):
    """Word and spin records on the outward branch with optional supplied transfers."""
    s, _, b, _, e = aperture
    h, k = stock(b), stock(e)
    gates = (I3, turn(s, b)), (I3, turn(b, e))
    spin = 1j * law.hat(axis)
    _, rays = np.linalg.eigh(spin)
    since_first = live.yes_no(live.dark(source, h) / 2)
    out = np.empty((2, 2, 3))
    for i, j in product(range(2), repeat=2):
        a, c = gates[0][i], gates[1][j]
        intermediate = a @ (source if exchange else h)
        next_book = live.yes_no(live.dark(intermediate, k) / 2)[j]
        received = c @ (intermediate if exchange else k)
        analyzer = c @ a @ rays
        out[i, j] = since_first[i] * next_book * abs(analyzer.conj().T @ received) ** 2
    np.testing.assert_allclose(out.sum(), 1, atol=TOL, rtol=0)
    return out


def spin_axes(aperture):
    native = PORT_VECTORS[aperture.relay_b.port]
    return frame(native)


def spin_summary(aperture, detection, stock, rng=None):
    contrasts, banks = [], []
    for name, axis in zip(
        ("transverse_x", "transverse_y", "gateway_axis"),
        spin_axes(aperture),
        strict=True,
    ):
        launches = circular(axis)
        probabilities = np.stack([detection(s) for s in launches])
        contrasts.append(float(np.max(abs(probabilities[1] - probabilities[0]))))
        if rng is None:
            continue
        clicks = np.stack([live.draw(rng, p) for p in probabilities])
        groups = {"two_branch_clicks": clicks.tolist()}
        record = {
            "axis": name,
            "largest_click_bin_contrast": float(np.max(abs(clicks[1] - clicks[0])))
            / live.STARTS,
        }
        for exchange in (False, True):
            label = "supplied_exchange" if exchange else "native_spin"
            probs = np.stack(
                [signed_spin_law(aperture, axis, s, stock, exchange) for s in launches]
            )
            expected = probs.sum(axis=(1, 2)) @ [-1.0, 0.0, 1.0]
            assert abs(expected[1] - expected[0] - (2.0 if exchange else 0.0)) < TOL
            counts = np.stack([live.draw(rng, p) for p in probs])
            signed = (counts.sum(axis=(1, 2)) @ [-1.0, 0.0, 1.0]) / live.STARTS
            groups[label] = counts.tolist()
            record[f"{label}_signed_contrast"] = float(signed[1] - signed[0])
        record["counts"] = groups
        banks.append(record)
    assert max(contrasts) < TOL
    return max(contrasts), banks


def labels(aperture):
    return {
        name: [str(site.owner), site.port]
        for name, site in zip(APERTURE._fields, aperture, strict=True)
    }


def run(protocol):
    aperture_list, offered, stock, owners, gateway_audit = tape_data(protocol)
    rows = []
    for aperture in aperture_list:
        axes, detection = apparatus(aperture, stock)
        response = tilt_summary(axes, detection)
        max_spin_diff, _ = spin_summary(aperture, detection, stock)
        silent_branches = [
            silent(aperture.relay_a, aperture.remote_a),
            silent(aperture.relay_b, aperture.remote_b),
        ]
        assert any(silent_branches)
        assert all(
            max(abs(np.array(row))) < TOL
            for row, off in zip(response["gain"], silent_branches, strict=True)
            if off
        )
        rows.append(
            {
                "ports": labels(aperture),
                "tilts": response,
                "silent_branches": silent_branches,
                "max_spin_bin_difference": max_spin_diff,
            }
        )
    count = len(rows)
    assert count > 2
    strongest = max(range(count), key=lambda i: rows[i]["tilts"]["singular_values"][0])
    selected = sorted({0, count // 2, count - 1, strongest})
    # Every joint histogram bin and every reduced term in the count bounds.
    comparisons = (
        len(selected) * len(SEEDS) * (3 * 12 * (64 + 2) + 3 * 2 * (64 + 2 * 13))
    )
    assert comparisons < live.BUDGET
    for index in selected:
        aperture = aperture_list[index]
        row = rows[index]
        row["labs"] = []
        for seed in SEEDS:
            rng = np.random.default_rng(np.random.SeedSequence((seed, index)))
            lab = {"seed_sequence": [seed, index]}
            for label in ("native", "pinch", "second_contact_parked"):
                axes, detection = apparatus(aperture, stock, label)
                expected = tilt_summary(axes, detection)
                measured = tilt_summary(axes, detection, rng)
                assert (
                    np.max(abs(np.array(measured["gain"]) - expected["gain"]))
                    <= live.GAIN_RADIUS
                )
                if label != "native":
                    assert expected["singular_values"][1] < TOL
                    lo, hi = measured["determinant_interval_99"]
                    assert lo <= 0 <= hi
                if label == "native":
                    _, spin = spin_summary(aperture, detection, stock, rng)
                    for item in spin:
                        assert item["largest_click_bin_contrast"] <= 2 * live.RADIUS
                        assert (
                            abs(item["native_spin_signed_contrast"]) <= 4 * live.RADIUS
                        )
                        assert (
                            abs(item["supplied_exchange_signed_contrast"] - 2)
                            <= 4 * live.RADIUS
                        )
                    lab["spin"] = spin
                lab[label] = measured
            row["labs"].append(lab)
    result = {
        "formation_tape_sha256": sha256(TAPE.read_bytes()).hexdigest(),
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "core_owners": owners,
        "gateway_audit": gateway_audit,
        "offered_apertures": offered,
        "enrolled_apertures": count,
        "source_ports": len({r.source for r in aperture_list}),
        "source_owners": len({r.source.owner for r in aperture_list}),
        "verified_stocks": stock.cache_info().currsize,
        "computed_rank_two": sum(
            row["tilts"]["singular_values"][1] > TOL for row in rows
        ),
        "computed_rank_one": sum(
            row["tilts"]["singular_values"][0] > TOL for row in rows
        ),
        "largest_computed_gain": rows[strongest]["tilts"]["singular_values"][0],
        "maximum_exact_spin_bin_difference": max(
            row["max_spin_bin_difference"] for row in rows
        ),
        "held_indices": selected,
        "calibration_index": strongest,
        "count_banks_resolving_rank_two": sum(
            lo * hi > 0
            for i in selected
            for lab in rows[i]["labs"]
            for lo, hi in [lab["native"]["determinant_interval_99"]]
        ),
        "starts_per_bank": live.STARTS,
        "minimum_joint_count_coverage": 0.99,
        "functions_counted": comparisons,
        "simultaneous_indicator_radius": live.RADIUS,
        "rows": rows,
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol)
    target = HERE / "results.json.gz"
    raw = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    elif gzip.decompress(target.read_bytes()) != raw:
        raise ValueError("level-202 aperture receipt differs")
    print(
        json.dumps({name: v for name, v in result.items() if name != "rows"}, indent=2)
    )


if __name__ == "__main__":
    main()
