"""Classify the recorded sector words and original two-reader coincidences."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.executable_model import rotations
from model.experiments.mamenas_visser_defect_catalogue.__main__ import RECEIPT as SHAPES
from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive, open_source, read_bytes

from ...row_22.archive_colour_families import measure as excerpts


HERE = Path(__file__).parent
RESULT = HERE / "protected-shapes.json"
SWEEPS = (1, 1000)
POPCOUNT = np.array([mask.bit_count() for mask in range(4096)], dtype=np.uint8)


def shape_lookup():
    shapes = json.loads(SHAPES.read_bytes())["shapes"]
    lookup = np.full(4096, -1, dtype=int)
    for idx, shape in enumerate(shapes):
        marked = [i for i, bit in enumerate(shape["word"]) if bit == "1"]
        labels = {sum(1 << turn[i] for i in marked) for turn in rotations()}
        assert len(labels) == shape["orientations"] and min(labels) == int(shape["word"][::-1], 2)
        assert np.all(lookup[list(labels)] < 0)
        lookup[list(labels)] = idx
    assert np.all(lookup >= 0)
    return shapes, lookup


def summarize(words_bytes, click_bytes, run):
    word_sha = sha256(words_bytes).hexdigest()
    assert word_sha == run["summary"]["records_sha256"]["words"]
    words = np.frombuffer(words_bytes, dtype="<u2")
    assert len(words) == run["summary"]["core_owners"] and np.max(words) < 4096
    shapes, lookup = shape_lookup()
    classes = lookup[words]
    size = len(shapes)
    owners = np.bincount(classes, minlength=size)
    example = np.full(size, len(words))
    block = 2**18
    for start in range(0, len(words), block):
        stop = min(start + block, len(words))
        np.minimum.at(example, classes[start:stop], np.arange(start, stop))
    results = [{"word": s["word"], "marks": s["second_sector_ports"], "owners": int(n),
                "example_row": int(i), "example_word": f"{words[i]:012b}"[::-1]}
               for s, n, i in zip(shapes, owners, example, strict=True)]
    reference = json.loads(gzip.decompress(excerpts.RECEIPT.read_bytes()))
    excerpts.verify_excerpt(reference["excerpts"], run["archive"], reference["source"])
    sweep_digests = {}
    reader_totals = {}
    for sweep, payload in zip(SWEEPS, click_bytes, strict=True):
        sweep_digests[str(sweep)] = sha256(payload).hexdigest()
        if sweep == 1000:
            enrollment = json.loads((HERE / "lepton_search/archive-enrollment.json").read_bytes())
            assert sweep_digests[str(sweep)] == enrollment["click_sweep_sha256"][str(sweep)]
        readers = np.frombuffer(payload, dtype="<u2").reshape(len(words), 2)
        assert np.max(readers) < 4096
        reader_totals[str(sweep)] = {
            "port_comparisons": 12 * len(words),
            "clicks_A": int(POPCOUNT[readers[:, 0]].sum()),
            "clicks_B": int(POPCOUNT[readers[:, 1]].sum()),
        }
        for owner in reference["excerpts"]:
            known = np.frombuffer(bytes.fromhex(owner["clicks_hex"]), dtype="<u2").reshape(1000, 2)
            np.testing.assert_array_equal(readers[owner["reported_row"]], known[sweep - 1])
        total = np.zeros((size, 2), dtype=np.int64)
        for start in range(0, len(words), block):
            end = min(start + block, len(words))
            both = readers[start:end, 0] & readers[start:end, 1]
            marked = words[start:end]
            for sector, mask in enumerate((marked ^ 4095, marked)):
                counts = np.bincount(classes[start:end], weights=POPCOUNT[both & mask], minlength=size)
                total[:, sector] += counts.astype(np.int64)
        for row, counts in zip(results, total, strict=True):
            row[f"sweep_{sweep}_both_clicks_clear_marked"] = counts.tolist()
        reader_totals[str(sweep)]["both_clicks"] = int(total.sum())
    return {"source": run["archive"]["prefix"] + "/full.records.npz",
            "etag": run["archive"]["objects"]["full.records.npz"]["etag"],
            "words_sha256": word_sha, "click_sweep_sha256": sweep_digests, "reader_totals": reader_totals,
            "core_owners": len(words), "distinct_addressed_words": int(np.count_nonzero(np.bincount(words))),
            "shapes": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--archive", help="Original NPZ path or S3 URI")
    src.add_argument("--files", type=Path, nargs=3, metavar=("WORDS", "CLICKS_1", "CLICKS_1000"))
    parser.add_argument("--write", action="store_true", help="Save the census instead of verifying it")
    args = parser.parse_args()
    run = json.loads(excerpts.RUN.read_bytes())
    if args.files:
        words, *clicks = [p.read_bytes() for p in args.files]
    else:
        with open_source(args.archive) as stream:
            archive = RecordArchive(stream)
            if archive.metadata["records_sha256"] != run["summary"]["records_sha256"]:
                raise ValueError("Record archive does not match the published run")
            etag = getattr(getattr(stream, "raw", None), "etag", None)
            if etag and etag != run["archive"]["objects"]["full.records.npz"]["etag"]:
                raise ValueError("S3 object version differs from the registered archive")
            n = archive.owner_count
            words = read_bytes(stream, archive.offsets["words"], 2*n)
            clicks = [read_bytes(stream, archive.offsets["click_words"] + (s-1)*4*n, 4*n) for s in SWEEPS]
    data = summarize(words, clicks, run)
    if args.write:
        RESULT.write_text(json.dumps(data, indent=2) + "\n")
    elif json.loads(RESULT.read_bytes()) != data:
        raise ValueError("Protected-shape census differs from the deposited readout")
    print(f"{data['core_owners']:,} cells, {data['distinct_addressed_words']:,} words, {len(data['shapes'])} shapes")


if __name__ == "__main__":
    main()
