"""Check the shared-domain join and physical origin of the slot numbers independently."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUN = "level202-r13952"
MANIFEST = HERE.parents[3] / "cloud" / "receipts" / RUN / "manifest.json"
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
JOIN = "3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387"
ROW = np.dtype([("origin", "<u4"), ("rest", "V7")])


def verify(path, sha):
    with path.open("rb") as fd:
        assert hashlib.file_digest(fd, "sha256").hexdigest() == sha


def run(joined, layout, material):
    verify(MANIFEST, PIN)
    verify(joined, JOIN)
    doc = json.loads(MANIFEST.read_bytes())
    n = doc["owners"]
    meta = json.loads((layout / "layout.json").read_text())
    assert meta["manifest"] == PIN and meta["source"] == JOIN
    verify(layout / "index.i32", meta["index"])
    iid = np.memmap(layout / "index.i32", mode="r", dtype="<i4", shape=(n,))
    data = np.memmap(joined, mode="r", dtype=ROW)
    for fn in ["neighbors.u32", "electric.i8"]:
        verify(layout / fn, doc["files"][f"{RUN}/material/{fn}"]["sha256"])
    ends = np.memmap(layout / "neighbors.u32", mode="r", dtype="<u4", shape=(n, 3))
    flux = np.memmap(layout / "electric.i8", mode="r", dtype="i1", shape=(n, 8))
    read_hash = {}
    total = 0
    outside = 0
    absent = 0
    missing = 0
    slots = np.zeros((3, 3), np.int64)
    cut = np.zeros(3, np.int64)
    block = 1 << 19
    last = -1
    for filename, dtype, width in (
        ("keys.u64", "<u8", 1),
        ("core-mask.u8", "u1", 1),
        ("reverse.u8", "u1", 3),
    ):
        print("Verifying", filename, flush=True)
        dig = hashlib.sha256()
        with (material / filename).open("rb") as source:
            for base in range(0, n, block):
                raw = source.read(block * np.dtype(dtype).itemsize * width)
                dig.update(raw)
                buf = np.frombuffer(raw, dtype=dtype).reshape(-1, width)
                assert len(buf) == min(block, n - base)
                local = iid[base : base + block]
                mask = local >= 0
                if filename == "keys.u64":
                    assert int(buf[0, 0]) > last and np.all(buf[1:, 0] > buf[:-1, 0])
                    last = int(buf[-1, 0])
                    keep = buf[mask, 0]
                    assert np.array_equal(
                        keep, data["origin"][total : total + len(keep)]
                    )
                    assert np.array_equal(
                        local[mask], np.arange(total, total + len(keep))
                    )
                    total += len(keep)
                elif filename == "core-mask.u8":
                    assert np.all(buf[mask, 0] == 1)
                else:
                    for s in range(3):
                        ids = np.flatnonzero(mask) + base
                        back = buf[mask, s]
                        peer = ends[ids, s]
                        assert np.all(back <= 2)
                        available = peer < n
                        missing += int(np.sum(~available))
                        ids, peer, back = [x[available] for x in (ids, peer, back)]
                        assert np.array_equal(ends[peer, back], ids)
                        x, y = flux[ids, s].astype(int), flux[peer, back].astype(int)
                        assert np.array_equal(x == -128, y == -128)
                        assert np.all((x == -128) | (x + y == 0))
                        both = iid[peer] >= 0
                        outside += int(np.count_nonzero(~both))
                        absent += int(np.count_nonzero(both & (x == -128)))
                        slots[s] += np.bincount(back[both & (x != -128)], minlength=3)
                        cut[s] += np.count_nonzero(~both & (x != -128))
            assert not source.read(1)
        read_hash[filename] = dig.hexdigest()
        assert (
            read_hash[filename] == doc["files"][f"{RUN}/material/{filename}"]["sha256"]
        )
    assert total == len(data)
    return {
        "manifest": PIN,
        "matched": JOIN,
        "source": read_hash,
        "origins": total,
        "all_core": True,
        "off_board": missing,
        "off_panel": outside,
        "off_panel_attended": cut.tolist(),
        "overlap_attended": slots.tolist(),
        "overlap_declined": absent,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("joined", type=Path)
    parser.add_argument("contacts", type=Path)
    parser.add_argument("material", type=Path)
    args = parser.parse_args()
    results = run(args.joined, args.contacts, args.material)
    print(json.dumps(results, indent=2))
