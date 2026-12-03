"""Join every published footprint to its strict repairs and stated entropy registers.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import csv
import gzip
from collections import Counter
from hashlib import file_digest
import io
import json
from math import log
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
import shutil

import numpy as np

ROOT = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/"
FAMILIES = ROOT + "20261201-versioned-v3/observations/tests/particle-search/defect-families/"
CATALOGUE_SHA = "58a10d3b14f35fe28e9aad34a2bcd9f818495b86fa6c5d85143b32c5b9882503"
SEAM_FIELDS = ("component_id", "first_offset", "first_slot", "second_offset", "second_slot",
               "seam_sign", "left_face_id", "left_curl", "right_face_id", "right_curl")
COLUMNS = ("component_id", "shape", "edges", "positive_marked_seams", "third_receipts",
           "lower_z", "upper_z", "site_work_gaps", "bond_work_half_gaps",
           "endpoint_load_entropy_change_nats", "ordered_seam_load_entropy_change_nats",
           "empirical_signed_entropy_nats")


def sha256(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def fetch_checked(path, url, digest):
    if not path.is_file() and url.startswith(ROOT + "20261201-"):
        raise FileNotFoundError(f"Historical analysis requires the private archive member {path} (SHA-256 {digest})")
    if not path.is_file():
        path.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=path.parent, delete=False) as temp:
            scratch = Path(temp.name)
            try:
                with urlopen(url, timeout=120) as response:
                    shutil.copyfileobj(response, temp)
                temp.flush()
                if sha256(scratch) != digest:
                    raise ValueError(f"Wrong downloaded digest for {path.name}")
                scratch.replace(path)
            finally:
                scratch.unlink(missing_ok=True)
    if sha256(path) != digest:
        raise ValueError(f"Wrong cached digest for {path.name}")
    return path


def catalogue_inputs(cache, board):
    manifest = fetch_checked(cache / "catalogue.json", FAMILIES + "catalogue.json", CATALOGUE_SHA)
    files = json.loads(manifest.read_bytes())["files"]
    paths = []
    hashes = {"catalogue.json": CATALOGUE_SHA}
    for kind in ("properties", "seams"):
        name = f"{board}-{kind}.csv.gz"
        hashes[name] = files[name]["sha256"]
        paths.append(fetch_checked(cache / name, FAMILIES + name, hashes[name]))
    return *paths, hashes


def seam_columns(path):
    with gzip.open(path, "rt") as f:
        if tuple(next(csv.reader([f.readline()]))) != SEAM_FIELDS:
            raise ValueError("The signed seam index changed")
        return np.loadtxt(f, delimiter=",", dtype=[(k, np.int64) for k in SEAM_FIELDS], ndmin=1)


def binary_entropy(first, second):
    if min(first, second) < 0 or first + second <= 0:
        raise ValueError("The entropy needs at least one observed outcome")
    if min(first, second) == 0:
        return 0.0
    total = first + second
    return -sum((count / total) * log(count / total) for count in (first, second))


def write_board(board, properties_path, seams, bond_half_gaps, dest):
    """Write the per-footprint join. One value of work is one archived stroke on a replica."""
    ids, group, numbers = np.unique(seams["component_id"], return_inverse=True, return_counts=True)
    work = np.asarray(bond_half_gaps)
    if (len(work) != len(seams) or work.dtype.kind not in "iu" or np.any(work < 0)
            or not np.isin(seams["seam_sign"], (-1, 1)).all()):
        raise ValueError("Signed stroke ledger is incomplete")
    positives = np.bincount(group, weights=(seams["seam_sign"] == 1)).astype(int)
    half_gaps = np.bincount(group, weights=work).astype(int)
    expected = {"l13": (39823, 43540), "l202": (528330, 576998)}
    if (len(ids), len(seams)) != expected[board]:
        raise ValueError("Geometry component or seam missing from the published board")
    positions = dict(zip(map(int, ids), range(len(ids)), strict=True))
    signs, work_totals, both = Counter(), Counter(), Counter()
    ordered_nonzero = 0
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=dest.parent, delete=False) as tmp:
        scratch = Path(tmp.name)
    try:
        with gzip.open(properties_path, "rt", newline="") as source, scratch.open("wb") as sink:
            with gzip.GzipFile(filename="", fileobj=sink, mode="wb", mtime=0, compresslevel=6) as packed:
                with io.TextIOWrapper(packed, encoding="utf-8", newline="") as text:
                    writer = csv.writer(text, lineterminator="\n")
                    writer.writerow(COLUMNS)
                    for prop in csv.DictReader(source):
                        key = int(prop["component_id"])
                        i = positions.pop(key)
                        n, plus, net = int(numbers[i]), int(positives[i]), int(half_gaps[i])
                        lower, upper, reads = (int(prop[k]) for k in ("lower_z", "upper_z", "third_receipts"))
                        if n != int(prop["edges"]) or not 0 <= lower+upper <= reads or min(lower, upper) < 0:
                            raise ValueError(f"Record counts fail for component {key}")
                        ordered_h = binary_entropy(plus, n-plus)
                        z = binary_entropy(lower, upper) if lower+upper else None
                        writer.writerow((key, prop["shape"], n, plus, reads, lower, upper, n, net,
                                         format(-log(2), ".12g"), format(-ordered_h if ordered_h else 0, ".12g"),
                                         "" if z is None else format(z, ".12g")))
                        signs[lower+upper] += 1
                        both[prop["shape"]] += int(lower > 0 and upper > 0)
                        ordered_nonzero += int(ordered_h > 0)
                        work_totals[net] += 1
        if positions:
            raise ValueError("Property table lacks some components with measured seams")
        scratch.chmod(0o644)
        scratch.replace(dest)
    finally:
        scratch.unlink(missing_ok=True)
    return {
        "board": board, "footprints": len(ids), "marked_seams": len(seams),
        "site_work_gaps_total": len(seams), "bond_work_half_gaps_total": int(half_gaps.sum()),
        "stroke_count_by_bond_half_gaps": dict(sorted(Counter(map(int, work)).items())),
        "footprint_count_by_total_bond_half_gaps": dict(sorted(work_totals.items())),
        "signed_Z_receipts_per_footprint_histogram": dict(sorted(signs.items())),
        "footprints_with_both_observed_Z_signs_by_shape": dict(sorted(both.items())),
        "footprints_with_nonzero_ordered_load_entropy_change": ordered_nonzero,
        "endpoint_load_entropy_change_per_footprint_nats": -log(2),
        "matched_vacuum_regional_entropy_coverage": 0,
        "sha256_of_per_footprint_csv_gz": sha256(dest),
    }
