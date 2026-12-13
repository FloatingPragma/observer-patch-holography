"""Join local follow-up panels to the actual home reports arriving at observer 0."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.runs.read_selected import packed_blocks
from . import follow


BASE7904 = 56601947985446557142046047589214066294664252941931586740751162929564500292164119447400570899889168912278343529355951472640
# Extremal offsets in the sorted array, inclusive of halo.
RANGE7904 = (1359216640, 1610612735)
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def digest(path):
    h = sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def batch(arrays, keys, versions, codes, select, need, previous):
    """Seek adjacent versions within this journal block only. Avoid a global join."""
    owners, r, e, _, _, _, core = arrays
    targets = keys[select]
    if not len(targets):
        return []
    lo, hi = owners[:, 0].searchsorted(targets[[0, -1]])
    span = owners[lo : hi + 1, 0]
    indices = lo + span.searchsorted(targets)
    assert np.array_equal(owners[indices, 0], targets)
    slots = r[indices, 3]
    booked = e[indices, 7]
    starts = indices[
        (core[indices, 0] == 1) & (slots < 3) & (booked >= 0) & (booked != slots)
    ]
    found = []
    for i in starts:
        a = follow.extract(arrays, int(i))
        if a is None or previous.intersection(a["owners"]):
            continue
        positions = keys.searchsorted(np.array(a["owners"], dtype=np.uint64))
        if max(positions) >= len(keys) or not np.array_equal(
            keys[positions], a["owners"]
        ):
            continue
        if not select[positions].all():
            continue
        assert np.array_equal(codes[positions] % 4, a["loads"])
        arrival = [
            [int(versions[j]), int(codes[j]) // 4, int(codes[j]) % 4] for j in positions
        ]
        found.append(
            dict(
                archived=a,
                arrival=arrival,
                v4=follow.release(a),
                shifted_gate=follow.release(a, -1),
            )
        )
        previous.update(a["owners"])
        if len(found) == need:
            break
    return found


def run(root, source, limit=8):
    panel = json.loads(source.read_bytes())
    manifest = digest(root / "manifest.json")
    assert panel["manifest_sha256"] == manifest
    r = json.loads((root / "level202-central.json").read_bytes())
    path = root / r["journal"]
    assert digest(path) == r["journal_file_sha256"]
    electric = json.loads((root / "material/electric-summary.json").read_bytes())
    assert electric["shot"] == 0 and electric["seed"] == r["base_seed"] == panel["seed"]
    assert r["level"] == 202 and r["material_boundary"]["core_certified"]
    assert int(r["key_offset_base"]) == BASE7904
    arrays = follow.read_rows(root, r["buffered_owners"])
    offsets = arrays[0][:, 0]
    if manifest == PIN:
        assert (int(offsets[0]), int(offsets[-1])) == RANGE7904
    sample = [x["archived"] for x in panel["cases"]]
    old = json.loads(Path(__file__).with_name("follow.json").read_bytes())
    assert old["manifest_sha256"] == PIN
    anchors = [x["archived"] for x in old["cases"]]
    wanted = {k for a in sample + anchors for k in a["owners"]}
    matched = {}
    known = wanted.copy()
    beyond = []
    interior = []
    for k, v, c in packed_blocks(path, r["origin_count"]):
        for h in wanted:
            if int(k[0]) <= h <= int(k[-1]):
                j = int(k.searchsorted(np.uint64(h)))
                if int(k[j]) == h:
                    assert 0 <= v[j] <= r["last_exact_version"]
                    matched[h] = [int(v[j]), int(c[j]) // 4, int(c[j]) % 4]
        if len(beyond) < limit and r["last_exact_version"] > 7904:
            mask = (v > 7904) & ((k < RANGE7904[0]) | (k > RANGE7904[1]))
            beyond.extend(batch(arrays, k, v, c, mask, limit - len(beyond), known))
        if len(interior) < limit:
            mask = (v <= 7904) & (k >= RANGE7904[0]) & (k <= RANGE7904[1])
            interior.extend(batch(arrays, k, v, c, mask, limit - len(interior), known))

    def join(a):
        result = [matched.get(h) for h in a["owners"]]
        for record, load in zip(result, a["loads"], strict=True):
            assert record is None or record[2] == load
        return result

    joined = [dict(owners=a["owners"], arrival=join(a)) for a in sample]
    nested = []
    for a in anchors:
        i = int(offsets.searchsorted(np.uint64(a["owners"][0])))
        current = None
        if i < len(offsets) and offsets[i] == a["owners"][0]:
            current = follow.extract(arrays, i)
        same = current is not None and all(
            current[k] == a[k] for k in current if k not in ("rows", "source_sha256")
        )
        nested.append(
            dict(
                witness=a["witness"],
                footprint=a["footprint"],
                owners=a["owners"],
                same_comparisons=same,
                arrival=join(a),
            )
        )
    return dict(
        schema="reciprocal-seam-v4-arrival-1",
        run=panel["run"],
        seed=panel["seed"],
        manifest_sha256=manifest,
        source_sha256=digest(source),
        journal_sha256=r["journal_file_sha256"],
        version_limit=r["last_exact_version"],
        key_offset_base=r["key_offset_base"],
        receiver=r["observer_native_address"],
        supplier_offsets=r["supplier_offsets_by_native_slot"],
        arrival_columns=["version", "native_slot", "initial_load"],
        reference_manifest=PIN,
        reference_range=list(RANGE7904),
        input_cases=joined,
        catalogue=nested,
        beyond=beyond,
        interior=interior,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--limit", type=int, default=8)
    args = p.parse_args()
    if not __debug__ or args.limit < 1:
        p.error("Enable assertions and supply a positive limit")
    report = run(args.run, args.input, args.limit)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(
        args.output,
        "known",
        sum(x["same_comparisons"] for x in report["catalogue"]),
        "interior",
        len(report["interior"]),
        "beyond",
        len(report["beyond"]),
    )
