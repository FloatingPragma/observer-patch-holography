"""Verify the two public Collider links against the paired charge readings."""

from contextlib import closing
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
INDEX = "288263d7ac90aeccaa828def34a8ed7deef9c4886a909f983947e0ce71854f86"
BASE = ("https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/"
        "observations/audits/level202-r7904-defect-catalogue/catalogue/")
LINKS = {79044791452431: Fraction(0), 79044791453344: Fraction(1, 2)}


def require(ok, what):
    if not ok:
        raise ValueError(what)


def read(name, digest):
    with urlopen(BASE + name, timeout=60) as response:
        data = response.read()
    require(sha256(data).hexdigest() == digest, f"Digest mismatch for {name}")
    return data


def match(db, pair, example):
    # The catalogue orders addresses numerically. The journal comparison puts the double first.
    ordered = sorted(pair, key=lambda end: end["offset"])
    require(len(pair) == len(example) == 2, "Incomplete pair")
    rows = db.execute(
        "SELECT s.*, f.edges FROM seams AS s JOIN footprints AS f USING (component_id) "
        "WHERE s.first_offset=? AND s.second_offset=?", tuple(x["offset"] for x in ordered)
    ).fetchall()
    require(len(rows) == 1 and rows[0]["edges"] == 1, "Expected one single-seam footprint")
    record = rows[0]
    for sample, end in zip(example, pair, strict=True):
        require(all(sample[k] == end[k] for k in ("row", "slot", "offset", "load"))
                and sample["change_thirds"] == end["primary"], "Journal address or reading mismatch")
    for side, end, peer in zip(("first", "second"), ordered, reversed(ordered), strict=True):
        require(end["peer"] == peer["row"], "Different neighbour")
        for field, expected in (
            ("row", end["row"]), ("slot", end["slot"]), ("primary_flux_thirds", end["primary"]),
            ("initial_charge_thirds", end["charge"][0]), ("settled_charge_thirds", end["charge"][1]),
        ):
            require(record[f"{side}_{field}"] == expected, f"Mismatch at {side} {field}")
        require(end["charge"][1] - end["charge"][0] == end["primary"] == -peer["primary"],
                "Nonreciprocal charge change")
    # A single strict seam with zero incoming flux has energy (Delta q / e)^2 / 2.
    return record["component_id"], Fraction(ordered[0]["primary"]**2, 18)


def main():
    journal = json.loads((HERE / "receipt.json").read_bytes())
    native = json.loads((HERE / "ldc.json").read_bytes())
    index = json.loads(read("catalogue.json", INDEX))
    require(index["products_base"] == BASE and index["production"], "Different catalogue")
    for key in ("run", "release"):
        require(index[key] == journal[key] == native[key], "Different run or release")
    hashes = index["source_hashes"]
    require(hashes["registry_sha256"] == journal["manifest_sha256"] == native["manifest_sha256"]
            and hashes["files"]["electric.i8"] == journal["electric_sha256"], "Different preparation")
    parts = [part for part in index["parts"] if part["first"] <= min(LINKS) <= max(LINKS) <= part["last"]]
    require(len(parts) == 1, "Expected both pairs in one catalogue file")
    part = parts[0]
    data = gzip.decompress(read(part["file"], part["compressed_sha256"]))
    require(sha256(data).hexdigest() == part["sha256"], "Invalid expanded catalogue file")
    with closing(sqlite3.connect(":memory:")) as db:
        db.deserialize(data)
        db.row_factory = sqlite3.Row
        results = dict(match(db, pair, example) for pair, example in
                       zip(native["pairs"], journal["earliest_examples"], strict=True))
    require(results == LINKS, "Different catalogue links or field energy")
    for component, energy in results.items():
        print(f"https://ldc.floatingpragma.ai/catalogue.html?run={index['run']}&id={component}  U = {energy}")


if __name__ == "__main__":
    main()
