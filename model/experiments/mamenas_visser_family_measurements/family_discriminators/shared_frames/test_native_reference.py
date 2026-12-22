from hashlib import sha256
import gzip
import json

import numpy as np

from . import __main__ as study


def test_every_held_reference_and_its_repaired_and_parked_controls():
    data = json.loads((study.HERE / "results.json").read_bytes())
    raw = gzip.decompress((study.HERE / "native_reference.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == data["native_reference"]["full_banks_sha256"]
    held = json.loads(raw)
    assert len(held["records"]) == 160
    assert len({(r["level"], r["cell"]) for r in held["records"]}) == 160
    for level, d in held["levels"].items():
        assert d["native"]["cells"] == 80
        assert len(held["root_faces_with_all_eight"][level]) == 20
        assert d["native"]["unique_correct"] + d["native"]["ambiguous_in_either"] == 640
        assert (
            d["parked"]["unique_correct"] == 320
            and d["parked"].get("all_eight", 0) == 0
        )
    assert [held["levels"][level]["native"]["all_eight"] for level in ["12", "13"]] == [
        79,
        73,
    ]
    for source in held["records"]:
        for labs in source["arms"].values():
            for lab in labs:
                for lot, v in lab["held"].items():
                    assert (
                        np.sum(v["counts"]) == held["starts"]
                        and np.min(v["counts"]) >= 0
                    )
                    assert lab["key"][lot] in v["compatible"]
                assert all(
                    np.sum(h) == held["starts"] for h in lab["standards"].values()
                )
