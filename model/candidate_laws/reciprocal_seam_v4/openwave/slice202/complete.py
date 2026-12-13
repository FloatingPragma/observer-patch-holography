"""Selected arrivals and continuing receiver checks on complete Level 8, 10, 13 spheres."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.runs.read_selected import packed_blocks
from . import follow
from .follow_arrival import digest


PINS = {
    8: "9d07963031855c80293882694d086fb310fa34ceefcdcb1ca84f551935cf57ce",
    10: "e2e8e20eb10c2821d274e064b26ed912feccdf463d6b462bfd74596d97568d3b",
    13: "33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45",
}
ROOT = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
)
WIDTH = 65536


class ConstantOrKey:
    """Complete spheres index material files directly by native key. All report."""

    def __init__(self, key):
        self.key = key

    def __getitem__(self, index):
        if isinstance(index, tuple):
            i, j = index
            assert j == 0
            return i if self.key else 1
        return (
            np.array(index, dtype="<u8")
            if self.key
            else np.ones(len(index), dtype=np.uint8)
        )


def acquire(archive, level):
    root = archive / f"level{level}"
    m = root / "manifest.json"
    assert digest(m) == PINS[level]
    meta = json.loads(m.read_bytes())
    n = meta["owners"]
    assert meta["reporting_owners"] == n == 20 * 4**level

    def checked(path):
        assert (
            digest(path)
            == meta["files"][f"level{level}/" + str(path.relative_to(root))]["sha256"]
        )
        return json.loads(path.read_bytes())

    center = checked(root / f"level{level}-observer0.json")
    electric = checked(root / "material/electric-summary.json")
    assert center["closure_certified"] and center["observer_native_address"] == "0"
    assert int(center["key_offset_base"]) == 0 and center["level"] == level
    assert (
        center["base_seed"] == meta["seed"] == electric["seed"] == 2026120113
        and electric["shot"] == 0
    )
    assert center["seal_version"] == meta["last_exact_version"] + 1
    assert center["origin_count"] == meta["origin_count"]
    arrays = [ConstantOrKey(True)]
    for name, dtype, width in follow.FILES[1:-1]:
        path = root / "material" / name
        assert path.stat().st_size == n * np.dtype(dtype).itemsize * width
        arrays.append(np.memmap(path, mode="r", dtype=dtype, shape=(n, width)))
    arrays.append(ConstantOrKey(False))
    _, r, e, adj, *_ = arrays
    segments = []
    candidates = []
    for start in [0, center["deepest_origin_key_offset"]]:
        stop = start + WIDTH
        assert stop <= n
        fingerprints = {
            name: sha256(table[start:stop].tobytes()).hexdigest()
            for (name, _, _), table in zip(
                follow.FILES[1:-1], arrays[1:-1], strict=True
            )
        }
        x, y = r[start:stop, 3], e[start:stop, 7]
        ids = start + np.flatnonzero((x < 3) & (y >= 0) & (x != y))
        choices = []
        for i in ids:
            neighbors = adj[i, [r[i, 3], e[i, 7]]]
            if any(k < start or k >= stop for k in neighbors):
                continue
            a = follow.extract(arrays, int(i))
            if a is not None:
                choices.append(a)
        candidates.append(choices)
        segments.append(
            dict(
                first=start,
                stop_exclusive=stop,
                prefix_sha256=fingerprints,
                candidates=len(choices),
            )
        )
    path = root / center["journal"]
    assert (
        digest(path)
        == center["journal_file_sha256"]
        == meta["files"][meta["journal"]]["sha256"]
    )
    print(level, "journal checked, locating origin loads", flush=True)
    targets = sorted(
        {i for group in candidates for x in group for i in x["owners"]}
        | {center["deepest_origin_key_offset"], 0}
    )
    wanted = np.array(targets, dtype="<u8")
    hits = {}
    for k, v, c in packed_blocks(path, center["origin_count"]):
        active = wanted[(wanted >= k[0]) & (wanted <= k[-1])]
        for pos, h in zip(k.searchsorted(active), active, strict=True):
            if k[pos] == h:
                hits[int(h)] = [int(v[pos]), int(c[pos]) // 4, int(c[pos]) % 4]
        if k[-1] >= wanted[-1]:
            break
    deep = center["deepest_origin_key_offset"]
    assert (
        hits[deep][0] == center["last_exact_version"]
        and hits[deep][2] == center["deepest_origin_load"]
    )
    assert hits[0][:2] == [0, 3]
    for choices, segment in zip(candidates, segments, strict=True):
        cases = []
        used = set()
        for a in choices:
            if not all(i in hits and i not in used for i in a["owners"]):
                continue
            arrival = [hits[i] for i in a["owners"]]
            assert a["loads"] == [entry[2] for entry in arrival]
            assert all(0 <= t[0] < center["seal_version"] for t in arrival)
            used.update(a["owners"])
            cases.append(dict(archived=a, arrival=arrival))
            if len(cases) == 8:
                break
        assert len(cases) == 8
        segment["cases"] = cases
    print(level, "two complete panels", flush=True)
    return dict(
        level=level,
        manifest_sha256=PINS[level],
        seed=meta["seed"],
        owners=n,
        journal_sha256=center["journal_file_sha256"],
        origins=center["origin_count"],
        components=center["complete_graph_census"]["components"],
        last_exact_version=center["last_exact_version"],
        seal=center["seal_version"],
        suppliers=center["supplier_offsets_by_native_slot"],
        deepest=hits[deep],
        home=hits[0],
        paired_clock_samples=center["clock_readout"][
            "v3_updates_with_paired_clock_sample"
        ],
        segments=segments,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path, default=ROOT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    output = Path(__file__).with_name("complete.json")
    data = dict(
        release="20261203-electric-seams-v1",
        spheres=[acquire(args.archive, i) for i in PINS],
    )
    if args.write:
        output.write_text(json.dumps(data, indent=2) + "\n")
    assert data == json.loads(output.read_bytes())


if __name__ == "__main__":
    main()
