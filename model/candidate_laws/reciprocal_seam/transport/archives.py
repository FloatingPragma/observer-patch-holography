"""Read the pinned Reciprocal Seam v3 records used in the capacity comparison."""

import hashlib
import io
import json
from pathlib import Path

import numpy as np

from .. import RELEASE
from ..cloud.expanded_slice import columns
from ..engine import native_inputs
from ..runs.replay import DEFAULT_SEED


SPHERE_FILES = {
    level: f"level{level}-seed{DEFAULT_SEED}.npz"
    for level in (1, 2, 3, 4)
}
SELECTED_STEMS = {
    "level8": "level8-observer0",
    "level10": "level10-observer0",
    "level202-r2582": "level202-central",
    "level202-r3000": "level202-r3000/level202-central",
}

# Stored byte counts and SHA-256 from the release observations/catalogue.json.
PINS = {
    SPHERE_FILES[1]: (9295, "574d16d4b8dc1f89248b13d1d0348984a85098cab3195fd626b2b6affb014fd0"),
    SPHERE_FILES[2]: (98791, "69e22fb5a43ade527d50ef049176284fe7d72ec076d74e8d7603874f1a3762e1"),
    SPHERE_FILES[3]: (1417077, "9a8b11adcfbc3c3e37992c2527a1254704c2e56979920cb9204c484160116a26"),
    SPHERE_FILES[4]: (24439140, "ec194900cf8e45500cd22b701a0bf1a1ba6ac27989130995a68ccf48c2b6acf6"),
    SELECTED_STEMS["level8"] + ".json": (3216, "ac2f92694725b6984fb5dd0d2501dd69b7c7fa34884ce043fe75f093d92628f9"),
    SELECTED_STEMS["level8"] + "-journal.npz": (791596, "bee8b91a9d79a601788720279e46e80fd1056947d67f857588ec404fe89b3aca"),
    SELECTED_STEMS["level10"] + ".json": (6723, "3cd51f38bf94f75f4e1ec7199b187a91ba78e8b859fd606342e4b2baa05b3c6c"),
    SELECTED_STEMS["level10"] + "-journal.npz": (12356698, "10686aed822a5a28d4b5c8a17cba049524f121d55e83e769d2687f457dcb0f1b"),
    SELECTED_STEMS["level202-r2582"] + ".json": (3634, "1aaf8f87b781a5b9957082f2ae2c6a6d93e1ca40cb7d222816d281f7b6fb74c1"),
    SELECTED_STEMS["level202-r2582"] + "-journal.npz": (5911533, "17f9af9e78aa88b39f36c959d5cb8cc9c03ea14948d8ddb1e407eda6ee744350"),
    SELECTED_STEMS["level202-r3000"] + ".json": (4304, "7b0cb2fbf44bc06bb86ce64ee9fb8cf8f8695e40c7859d21940c919c6df0f1ac"),
    SELECTED_STEMS["level202-r3000"] + "-journal.npz": (7966604, "678481eca82ea952d3d9fc9c170af75d252f8dd8d711c2205dca4f3813f22318"),
}


def _read(runs_dir, relative):
    content = (Path(runs_dir) / relative).read_bytes()
    size, digest = PINS[relative]
    if len(content) != size or hashlib.sha256(content).hexdigest() != digest:
        raise ValueError(f"release size or SHA-256 mismatch for {relative}")
    return content


def _array(archive, name, shape, dtype):
    data = archive[name]
    if data.shape != shape or data.dtype != np.dtype(dtype):
        raise ValueError(f"unexpected shape or dtype for {name}")
    return data


def _material(neighbors, reverse, rows):
    """Include the closed slots of a complete sphere in its endpoint check."""
    ports, loads = native_inputs(neighbors, reverse, rows)
    # The native reader checks shared sharp readings on enrolled gateways.
    # Closed marks in the disclosure comparison also consume the abstentions.
    gate = rows[:, 4:7]
    closed = (gate >> 4) == 3
    own = gate & 3
    other_copy = (gate[neighbors, reverse] >> 2) & 3
    depth = rows[:, 8:14].copy().view("<u2")
    if (depth == 65535).any() or (own[closed] > 2).any() or (own[closed] != other_copy[closed]).any():
        raise ValueError("exterior depth or inconsistent closed-gateway receipt on a complete sphere")
    peers = np.full((len(ports), 3), -1, dtype=np.int32)
    for owner, enrolled in enumerate(ports):
        for slot, peer in enrolled:
            peers[owner, slot] = peer
    return peers, np.asarray(loads, dtype=np.uint8)


def load_sphere(runs_dir: Path, level: int):
    """Return enrolled peers (-1 for absent), home loads and [receiver,origin] receipts."""
    size = 20 * 4**level
    content = _read(runs_dir, SPHERE_FILES[level])
    with np.load(io.BytesIO(content), allow_pickle=False) as archive:
        if (_array(archive, "level", (), "<i2") != level
                or _array(archive, "seed", (), "<u8") != DEFAULT_SEED):
            raise ValueError("unexpected sphere preparation")
        peers, loads = _material(
            _array(archive, "neighbors", (size, 3), "<u4"),
            _array(archive, "reverse", (size, 3), "u1"),
            _array(archive, "primary_rows", (size, 48), "u1"),
        )
        receipts = _array(archive, "first_receipts", (size, size), "<u2")
        if not np.array_equal(receipts.diagonal(), (loads << 2) | 3):
            raise ValueError("local version-zero receipt disagrees with the material reading")
    return peers, loads, receipts


def selected_metadata(runs_dir: Path, key: str):
    return json.loads(_read(runs_dir, SELECTED_STEMS[key] + ".json"))


def _decode_selected(archive_stream, info):
    offsets, versions, kinds = columns(archive_stream)
    shape = (info["origin_count"],)
    if (offsets.shape != shape or versions.shape != shape or kinds.shape != shape or kinds.dtype != np.uint8):
        raise ValueError("selected journal columns disagree with the recorded domain")
    # Sorted origin offsets can exceed 32 bits. The level-202 native base
    # itself is wider than uint64 and must be added as a Python integer.
    if (offsets[1:] <= offsets[:-1]).any():
        raise ValueError("origins must be unique and in increasing address order")
    last = info["last_exact_version"]
    if versions.min() < 0 or versions.max() != last:
        raise ValueError("arrival version outside the recorded domain")
    if (np.bincount(versions) == 0).any():
        raise ValueError("empty update before the last recorded arrival")
    slots, loads = np.divmod(kinds, 4)
    home = int(info["observer_native_address"]) - int(info["key_offset_base"])
    if ((slots > 3).any() or (loads > 2).any()
            or not np.array_equal(offsets[versions == 0], [home])
            or not np.array_equal(slots == 3, versions == 0)):
        raise ValueError("invalid ingress, local origin or sharp load")
    if (np.bincount(loads, minlength=3).tolist() != info["load_counts"]
            or np.bincount(slots, minlength=4).tolist() != info["ingress_counts_slots_0_1_2_self"]):
        raise ValueError("selected journal differs from the published ingress or load census")
    for slot, supplier in enumerate(info["supplier_offsets_by_native_slot"]):
        direct = offsets[(versions == 1) & (slots == slot)]
        if not np.array_equal(direct, [] if supplier is None else [supplier]):
            raise ValueError("first-version origin differs from the native supplier")
    if info["closure_certified"]:
        if info["seal_version"] != last + 1 or info["first_halo_version"] is not None:
            raise ValueError("invalid selected sphere seal")
    elif info["first_halo_version"] != last + 1 or info.get("seal_version") is not None:
        raise ValueError("invalid selected prefix boundary")
    return offsets, versions, slots, loads


def load_selected(runs_dir: Path, key: str):
    """Return sorted native origin offsets, arrival versions, ingress slots and sharp loads."""
    relative = SELECTED_STEMS[key] + "-journal.npz"
    info = selected_metadata(runs_dir, key)
    if (info["release"] != RELEASE or info["journal"] != Path(relative).name
            or (info["journal_file_bytes"], info["journal_file_sha256"]) != PINS[relative]):
        raise ValueError("selected metadata identifies a different archive")
    return _decode_selected(io.BytesIO(_read(runs_dir, relative)), info)
