"""Join certified Level 202 first-arrival records to matched local material and electric assays.

Run from the repository root with python -m model.candidate_laws.reciprocal_seam.cosmology.defects ARCHIVE OUTPUT.
"""
import argparse
from contextlib import ExitStack
from hashlib import file_digest, sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from ..runs.read_selected import packed_blocks


LAW = Path(__file__).resolve().parents[1]
RELEASE = "20261203-electric-seams-v1"
NATIVE = "18e3153e4cdb4ee1e436a6807e6e43aa17cc34e5f7e7bee6fe30abab2518ebc1"
ELECTRIC = "de9c49ec42ac42407e5ae7b99769b1100e94c415451c8d6a29e5190f2e3c27e5"
RADII = (2582, 3000, 7904)
BAND_ENDS = (0, 64, 512, 2048, 2582, 3000, 4096, 7904)
LAYOUT = {"keys.u64": ("<u8", 1), "core-mask.u8": ("u1", 1),
          "rows.u8": ("u1", 48), "electric.i8": ("i1", 8)}
PAYLOADS = ("vacant_or_double", "prepared_five_code_single", "formed_weak_pair_half")
SECTOR_ORDER = list(permutations(range(3)))


def check(condition, message):
    if not np.all(condition):
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def chart_product(keys, depth):
    """Barycentric centroid transforms for successive native triangle digits (low digit first)."""
    matrix = np.broadcast_to(np.eye(3, dtype=np.int32), (len(keys), 3, 3)).copy()
    corners = np.array([[[2, 1, 1], [0, 1, 0], [0, 0, 1]],
                        [[0, 0, 1], [2, 1, 1], [0, 1, 0]],
                        [[0, 1, 0], [0, 0, 1], [2, 1, 1]],
                        [[1, 0, 1], [1, 1, 0], [0, 1, 1]]], dtype=np.int32)
    for digit in range(depth):
        matrix = corners[(keys >> (2 * digit)) & 3] @ matrix
    return matrix


class NativeChart:
    """Split the registered 16-digit relative address chart into two 8-digit lookups."""
    def __init__(self, center_key):
        matrices = chart_product(np.arange(65536, dtype=np.uint64), 8)
        self.centroids = matrices.sum(axis=2, dtype=np.int32)
        self.matrices = matrices
        self.center = self.positions(np.array([center_key], dtype=np.uint64))[0]
        # Use direct sixteen-level construction to validate the accelerated addressing.
        examples = np.array([0, center_key, 1431127786, 1365534112, 4**16 - 1], dtype=np.uint64)
        check(self.positions(examples) == chart_product(examples, 16).sum(axis=2), "Chart factorization differs")
        self.sector_by_comparison = np.full(8, -1, dtype=np.int8)
        for index, order in enumerate(SECTOR_ORDER):
            ranks = np.argsort(order)
            code = 4 * int(ranks[0] < ranks[1]) + 2 * int(ranks[1] < ranks[2]) + int(ranks[0] < ranks[2])
            self.sector_by_comparison[code] = index

    def positions(self, keys):
        check(keys < 4**16, "Address outside the registered native chart")
        lower = self.centroids[keys & 65535]
        upper = self.matrices[keys >> 16]
        return np.einsum("nij,nj->ni", upper, lower)

    def sectors(self, keys):
        delta = self.positions(keys) - self.center
        x, y, z = delta.T
        # These six orderings are equal-angle sectors in the equilateral chart plane.
        # Coordinate order breaks ties at the sector boundaries.
        code = 4 * (x >= y) + 2 * (y >= z) + (x >= z)
        sectors = self.sector_by_comparison[code].copy()
        sectors[(x == 0) & (y == 0) & (z == 0)] = 6
        return sectors


def classes(index):
    labels = [(PAYLOADS.index(row["payload"]), row["initial_load"], row["settled_load"],
               row["initial_charge_thirds"], row["settled_charge_thirds"]) for row in index["native_stocks"]]
    table = np.full((3, 3, 3, 5, 5), -1, dtype=np.int8)
    for i, (p, qi, qf, ei, ef) in enumerate(labels):
        table[p, qi, qf, ei + 3, ef + 3] = i
    return labels, table


def composition(stock_counts, terminal_counts, labels):
    c = lambda mask: int(sum(n for n, label in zip(stock_counts, labels) if mask(*label)))
    return {
        "origins": int(stock_counts.sum()),
        "first_load_0_1_2": [c(lambda p, i, s, ei, ef: i == load) for load in range(3)],
        "retained_single_plus_e_over_3": c(lambda p, i, s, ei, ef: p == 1 and ef == 1),
        "formed_half_negative_e": c(lambda p, i, s, ei, ef: p == 2 and ef == -3),
        "formed_half_neutral": c(lambda p, i, s, ei, ef: p == 2 and ef == 0),
        "distinct_route_source_lower_Z_upper_Z_transverse": terminal_counts.tolist(),
    }


def sector_stat(rows):
    """Exposure-weighted RMS of mean initial sharp load over six chart sectors and a label shuffle control."""
    counts = np.asarray([row["first_load_0_1_2"] for row in rows], dtype=np.float64)
    sizes = counts.sum(axis=1)
    if np.any(sizes == 0):
        return None
    values = np.arange(3, dtype=np.float64)
    means = counts @ values / sizes
    size = sizes.sum()
    mean = float((counts.sum(axis=0) @ values) / size)
    pop_variance = float(counts.sum(axis=0) @ ((values - mean)**2) / size)
    observed = float(np.average((means - mean)**2, weights=sizes))
    # Finite-population expectation with observed exposure and label multiset held fixed.
    shuffled = pop_variance * (len(sizes) - 1) / (size - 1)
    return {"mean_initial_load": mean, "means_by_sector": means.tolist(),
            "weighted_rms_initial_load": observed**0.5,
            "sqrt_expected_squared_rms_under_uniform_label_shuffle": shuffled**0.5,
            "observed_to_shuffled_rms_ratio": (observed / shuffled)**0.5}


def measure(archive, radius):
    run = f"level202-r{radius}"
    folder = archive / run
    manifest_path = folder / "manifest.json"
    manifest = json.loads(manifest_path.read_bytes())
    pins = manifest["files"]
    check((manifest["run"], manifest["release"], manifest["native_kernel_sha256"], manifest["electric_kernel_sha256"])
          == (run, RELEASE, NATIVE, ELECTRIC), "Different run or electric law")
    def pinned(name):
        path = archive / name
        check(path.stat().st_size == pins[name]["bytes"] and digest(path) == pins[name]["sha256"],
              f"Input failed release digest: {name}")
        return path
    central = json.loads(pinned(manifest["receipt"]).read_bytes())
    journal = pinned(manifest["journal"])
    elec = json.loads(pinned(f"{run}/material/electric-summary.json").read_bytes())
    geometry = json.loads(pinned(f"{run}/material/geometry.json").read_bytes())
    check(central["release"] == elec["release"] == RELEASE and int(central["base_seed"]) == manifest["seed"] == elec["seed"]
          and elec["producer_sha256"] == ELECTRIC and elec["electric_sha256"] == manifest["electric_sha256"]
          and not central["closure_certified"] and central["last_exact_version"] == radius
          and central["first_halo_version"] == radius + 1 and geometry["address_width"] == 4
          and str(geometry["center"]) == central["observer_native_address"]
          and geometry["address_base"] == central["key_offset_base"], "Incompatible preparations or journal domain")
    index_dir = LAW / "openwave/flux_settling_20261203/excitation_catalogue"
    index_path = index_dir / f"{run}.json"
    index = json.loads(index_path.read_bytes())
    verify = json.loads((index_dir / f"{run}-verification.json").read_bytes())
    check(index["release"] == RELEASE and index["run"] == run and index["native_manifest_sha256"] == digest(manifest_path)
          and verify["index_sha256"] == digest(index_path), "Excitation census does not bind this acquisition")
    labels, table = classes(index)
    chart = NativeChart(int(geometry["center"]) - int(geometry["address_base"]))
    ends = np.asarray([v for v in BAND_ENDS if v <= radius])
    shape = (len(ends), 4, 7)  # version band, chosen supplier (3=self), sector (6=center)
    stocks = np.zeros((*shape, len(labels)), dtype=np.int64)
    terminals = np.zeros((*shape, 3), dtype=np.int64)
    core_stocks = np.zeros(len(labels), dtype=np.int64)
    core_terminals = np.zeros(3, dtype=np.int64)
    hashes = {name: sha256() for name in LAYOUT}
    journal_chunks = iter(packed_blocks(journal, central["origin_count"]))
    records = next(journal_chunks)
    offset = 0
    prior_key = -1
    with ExitStack() as stack:
        streams = {name: stack.enter_context((folder / "material" / name).open("rb")) for name in LAYOUT}
        for start in range(0, manifest["owners"], 262144):
            n = min(262144, manifest["owners"] - start)
            columns = {}
            for name, (dtype, width) in LAYOUT.items():
                raw = streams[name].read(n * width * np.dtype(dtype).itemsize)
                hashes[name].update(raw)
                columns[name] = np.frombuffer(raw, dtype).reshape(n, width) if width > 1 else np.frombuffer(raw, dtype)
            keys, mask, rows, field = [columns[k] for k in LAYOUT]
            check(int(keys[0]) > prior_key and keys[1:] > keys[:-1], "Native keys unordered")
            prior_key = int(keys[-1])
            keep = mask.astype(bool)
            check((field[:, 5:7] >= -3) & (field[:, 5:7] <= 1), "Unknown electric stock charge")
            stock = table[rows[:, 2], rows[:, 0], rows[:, 1], field[:, 5]+3, field[:, 6]+3]
            check(stock >= 0, "Stock combination absent from registered catalogue")
            terminal = np.full(n, -1, dtype=np.int8)
            distinct = (rows[:, 2] == 2) & (rows[:, 22] == 1) & (rows[:, 23] != rows[:, 3])
            terminal[distinct] = np.where(rows[distinct, 34] % 4 == 2, rows[distinct, 36] % 2, 2)
            core_stocks += np.bincount(stock[keep], minlength=len(labels))
            core_terminals += np.bincount(terminal[keep & distinct], minlength=3)
            while records is not None:
                sources, versions, kinds = records
                stop = int(np.searchsorted(sources, keys[-1], side="right"))
                if stop > offset:
                    source = sources[offset:stop]
                    v = versions[offset:stop]
                    kind = kinds[offset:stop]
                    pos = np.searchsorted(keys, source)
                    check(keys[pos] == source, "Journal source absent from native acquisition")
                    check(keep[pos] & (rows[pos, 0] == kind % 4), "Origin outside core or first load differs")
                    check((0 <= v) & (v <= radius) & ((v == 0) == (kind // 4 == 3)), "Invalid arrival or local slot")
                    group = ((np.searchsorted(ends, v) * 4 + kind // 4) * 7 + chart.sectors(source))
                    code = group * len(labels) + stock[pos]
                    stocks += np.bincount(code, minlength=stocks.size).reshape(stocks.shape)
                    active = distinct[pos]
                    tcode = group[active] * 3 + terminal[pos[active]]
                    terminals += np.bincount(tcode, minlength=terminals.size).reshape(terminals.shape)
                offset = stop
                if stop < len(sources):
                    break
                records = next(journal_chunks, None)
                offset = 0
        check(all(not stream.read(1) for stream in streams.values()), "Trailing native data")
    check(records is None and stocks.sum() == central["origin_count"], "Journal incompletely joined")
    check(core_stocks == [r["owners"] for r in index["native_stocks"]], "Independent reporting stock totals differ")
    check(stocks.sum(axis=(0, 2, 3)) == central["ingress_counts_slots_0_1_2_self"], "Ingress counts differ")
    check(all(h.hexdigest() == pins[f"{run}/material/{k}"]["sha256"] == index["native_stock_inputs_sha256"][k]
              for k,h in hashes.items()), "Material input failed SHA-256")
    total = composition(stocks.sum(axis=(0, 1, 2)), terminals.sum(axis=(0, 1, 2)), labels)
    check(total["first_load_0_1_2"] == central["load_counts"], "Arrival loads differ")
    bands = []
    for i, end in enumerate(ends):
        rows = [composition(stocks[i, :, j].sum(axis=0), terminals[i, :, j].sum(axis=0), labels) for j in range(6)]
        bands.append({"first_version": int(ends[i-1] + 1) if i else 0, "last_version": int(end),
                      "composition": composition(stocks[i].sum(axis=(0,1)), terminals[i].sum(axis=(0,1)), labels),
                      "chart_sectors": rows,
                      "chart_sector_load_statistic": sector_stat(rows)})
    grouped_slots = [composition(stocks[:, j].sum(axis=(0, 1)), terminals[:, j].sum(axis=(0, 1)), labels) for j in range(4)]
    return {"run": run, "manifest_sha256": digest(manifest_path), "central_journal_sha256": central["journal_file_sha256"],
            "electric_sha256": elec["electric_sha256"], "checked_material_digests": {k: h.hexdigest() for k,h in hashes.items()},
            "excitation_census_sha256": digest(index_path), "seed": manifest["seed"], "observer": central["observer_native_address"],
            "last_certified_version": radius, "first_buffer_version": radius+1,
            "core": composition(core_stocks, core_terminals, labels), "journal_origins": total,
            "unreached_reporting": composition(core_stocks - stocks.sum(axis=(0, 1, 2)), core_terminals - terminals.sum(axis=(0, 1, 2)), labels),
            "catalogue_complete_footprints": index["totals"], "catalogue_complete_footprint_lower_Z_upper_Z":
                [index["weak_branches"][key]["deliveries"] for key in ("lower_z", "upper_z")],
            "origin_groups_by_ingress_0_1_2_self": grouped_slots, "arrival_bands": bands}


def check_version_index(archive, run):
    """Read the independently ordered release index and check every band exposure and the first six directions."""
    directory = archive / "api" / run["run"]
    manifest = json.loads((archive / run["run"] / "manifest.json").read_bytes())
    index_path = directory / "versions.json"
    index = json.loads(index_path.read_bytes())
    check(digest(index_path) == manifest["files"][f"api/{run['run']}/versions.json"]["sha256"]
          and index["original_archive_sha256"] == run["central_journal_sha256"], "Different version index")
    offsets = index["offsets"]
    for band in run["arrival_bands"]:
        count = offsets[band["last_version"]+1] - offsets[band["first_version"]]
        check(count == band["composition"]["origins"], "Version-ordered index disagrees on band exposure")
    # Use the direct 16-digit recurrence and stable coordinate sort on the version-ordered
    # records. The main scan used 8-digit lookup tables on the origin-ordered acquisition.
    band = run["arrival_bands"][1]
    entry_type = np.dtype([("origin", "<u8"), ("ingress_load", "u1")])
    n = band["composition"]["origins"]
    with (directory / "version-entries.bin").open("rb") as stream:
        stream.seek(offsets[1] * entry_type.itemsize)
        records = np.frombuffer(stream.read(n * entry_type.itemsize), dtype=entry_type)
    center_key = int(index["observer"]) - int(index["key_offset_base"])
    keys = np.append(records["origin"], np.uint64(center_key)).astype(np.int64)
    xyz = np.ones((len(keys), 3), dtype=np.int32)
    for _ in range(16):
        q = keys % 4
        keys = keys // 4
        a, b, c = xyz.T
        corner = 2*a + b + c
        xyz = np.column_stack((np.choose(q, (corner, c, b, a+c)), np.choose(q, (b, corner, c, a+b)),
                               np.choose(q, (c, b, corner, b+c))))
    ordering = np.argsort(-(xyz[:-1] - xyz[-1]), axis=1, kind="stable")
    for j, order in enumerate(SECTOR_ORDER):
        in_sector = np.all(ordering == order, axis=1)
        loads = np.bincount(records["ingress_load"][in_sector] % 4, minlength=3)
        check(loads.tolist() == band["chart_sectors"][j]["first_load_0_1_2"], "Angular control differs")
    return {"version_index_sha256": digest(index_path), "matched_arrival_band_sizes": len(run["arrival_bands"]),
            "direct_chart_and_version_ordered_loads_checked_versions_1_through_64": n}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path, help="Release observations directory")
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    runs = [measure(args.archive, radius) for radius in RADII]
    for run in runs:
        run["independent_version_index_control"] = check_version_index(args.archive, run)
    for previous, current in zip(runs, runs[1:]):
        check(previous["arrival_bands"] == current["arrival_bands"][:len(previous["arrival_bands"])],
              "Matched nested arrival bands disagree")
    receipt = {"release": RELEASE, "native_kernel_sha256": NATIVE, "electric_kernel_sha256": ELECTRIC,
               "chart_sectors": [" >= ".join("xyz"[idx] for idx in order) for order in SECTOR_ORDER],
               "chart_convention": "Six equal-angle orderings of relative barycentric coordinates on the equilateral native triangle. Ties use x then y then z. The central origin has no direction.",
               "tracer": "First sharp load in central journal. Settled sharp charges are joined at the same address on the matched electric preparation. Terminal labels are local source booking records.",
               "nested_band_control": "Every shared band has identical chart-sector and composition counts across nested cuts of this receiver and seed.",
               "runs": runs}
    args.output.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
