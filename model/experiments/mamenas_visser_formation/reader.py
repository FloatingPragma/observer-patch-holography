"""Read one cell's entire public history from a sphere archive using only Python."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path


def peer(cfg, level, cell, slot):
    if level == 0:
        return cfg["root_neighbor"][cell][slot], cfg["root_reciprocal_slot"][cell][slot]
    parent, child = divmod(cell, 4)
    if child == 3:
        return 4 * parent + (slot + 1) % 3, 1
    if slot == 1:
        return 4 * parent + 3, (child + 2) % 3
    left = slot == 0
    other, back = peer(cfg, level - 1, parent, child if left else (child - 1) % 3)
    return 4 * other + ((back + 1) % 3 if left else back), (2 if left else 0)


def row(folder, level, cell, kind, size):
    with (folder / f"L{level}.{kind}").open("rb") as f:
        f.seek(cell * size)
        data = f.read(size)
    if len(data) != size:
        raise ValueError("Incomplete address")
    return data


def read(folder, level, cell):
    if not 0 <= level <= 13 or not 0 <= cell < 20 * 4**level:
        raise ValueError("Address outside the sphere")
    cfg = json.loads((folder / "protocol.json").read_text())
    r = row(folder, level, cell, "internal", 9)
    signs = int.from_bytes(r[2:6], "little")
    clicks = int.from_bytes(r[6:9], "little")

    def bits(n, count):
        return [(n >> i) & 1 for i in range(count)]

    sectors = bits(int.from_bytes(r[:2], "little"), 12)
    gates = row(folder, level, cell, "gates", 3)
    outside = row(folder, level, cell, "external", 3)
    links = []
    for j, (gate, data) in enumerate(zip(gates, outside, strict=True)):
        p, q = gate & 15, gate >> 4
        other, back = peer(cfg, level, cell, j)
        links.append(
            dict(
                port=p,
                peer_cell=other,
                peer_port=q,
                peer_slot=back,
                AB_sign=[1 - 2 * b for b in bits(data, 4)],
                readers_after_visit_1=bits(data >> 4, 2),
                readers_after_visit_4=bits(data >> 6, 2),
            )
        )
    result = dict(
        level=level,
        cell=cell,
        first_sectors=sectors,
        final_sectors=sectors,
        internal_AB_sign=[1 - 2 * b for b in bits(signs, 30)],
        internal_reader_A=bits(clicks, 12),
        internal_reader_B=bits(clicks >> 12, 12),
        external=links,
        all_AA_BB_signs=1,
        first_matching_AB_sign=1,
        initial_polarization_clicks=0,
    )
    if (folder / f"L{level}.external2").is_file():
        later = row(folder, level, cell, "internal2", 7)
        signs2 = bits(int.from_bytes(later[:4], "little"), 30)
        hits2 = bits(int.from_bytes(later[4:], "little"), 24)
        outside2 = row(folder, level, cell, "external2", 3)
        result["second_sweep"] = dict(
            internal_AB_sign_by_seam=[1 - 2 * b for b in signs2],
            internal_reader_A=hits2[:12],
            internal_reader_B=hits2[12:],
            external=[
                dict(
                    AB_sign=[1 - 2 * b for b in bits(v, 4)],
                    readers_after_visit_1=bits(v >> 4, 2),
                    readers_after_visit_4=bits(v >> 6, 2),
                )
                for v in outside2
            ],
        )
    return result


def control(folder, level, cell, arm):
    """Coupled draws for the aligned source under pinching, or the sharp blank."""
    r = read(folder, level, cell)
    cfg = json.loads((folder / "protocol.json").read_text())
    labels = r["first_sectors"] if arm == "pinch" else [0] * 12
    r["first_sectors"], r["final_sectors"], r["arm"] = labels, labels, arm
    for cut in (r, r["second_sweep"]):
        key = "internal_AB_sign" if cut is r else "internal_AB_sign_by_seam"
        cut[key] = [
            sign if labels[p] != labels[q] else 1
            for sign, (p, q) in zip(cut[key], cfg["internal_seams"], strict=True)
        ]
        cut["internal_reader_A"], cut["internal_reader_B"] = [0] * 12, [0] * 12
        for entry, gate in zip(cut["external"], r["external"], strict=True):
            other = int.from_bytes(
                row(folder, level, gate["peer_cell"], "internal", 9)[:2], "little"
            )
            if (
                arm == "blank"
                or labels[gate["port"]] == (other >> gate["peer_port"]) & 1
            ):
                entry["AB_sign"] = [1] * 4
            entry["readers_after_visit_1"], entry["readers_after_visit_4"] = (
                [0, 0],
                [0, 0],
            )
    return r


def shape_record(folder, level, port_word):
    if len(port_word) != 12 or set(port_word) - {"0", "1"}:
        raise ValueError("Supply twelve bits in port order, with port zero on the left")
    mask = int(port_word[::-1], 2)
    with (folder / "pattern_layout.bin").open("rb") as layout:
        layout.seek(120 + mask)
        shape_id = int.from_bytes(layout.read(1), "little")
    catalogue = json.loads((folder / "patterns.json").read_text())
    shape = catalogue["shapes"][shape_id]
    data = shape["levels"][str(level)]
    return dict(
        level=level,
        input_word=port_word,
        canonical_word=shape["word"],
        site_address_frame="canonical word port labels",
        recorded_cells=data["cells"],
        port_orbit_columns=catalogue["port_orbit_columns"],
        port_orbits=data["port_orbits"],
        ordered_internal_lag_counts=data["ordered_internal_lag_counts"],
        gateway_contingency_index=catalogue["gateway_contingency_index"],
        gateway_contingency=data["gateway_contingency"],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("level", type=int, nargs="?")
    ap.add_argument("cell", type=int, nargs="?")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--shape", metavar="TWELVE_BITS")
    ap.add_argument("--arm", choices=("native", "pinch", "blank"), default="native")
    a = ap.parse_args()
    if a.verify:
        manifest = json.loads((a.folder / "manifest.json").read_text())
        for name, entry in manifest["files"].items():
            path = a.folder / name
            with path.open("rb") as stream:
                if (
                    path.stat().st_size != entry["bytes"]
                    or file_digest(stream, "sha256").hexdigest() != entry["sha256"]
                ):
                    raise ValueError(f"Archive verification failed for {name}")
        print(f"Verified {len(manifest['files'])} files")
    elif a.level is not None and a.shape is not None:
        print(json.dumps(shape_record(a.folder, a.level, a.shape), indent=2))
    elif a.level is not None and a.cell is not None:
        record = (
            read(a.folder, a.level, a.cell)
            if a.arm == "native"
            else control(a.folder, a.level, a.cell, a.arm)
        )
        print(json.dumps(record, indent=2))
    else:
        ap.error("supply level and cell, or --verify")
