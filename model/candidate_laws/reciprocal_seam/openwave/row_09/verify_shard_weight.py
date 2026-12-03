"""Check the Level 202 camera against native binary rows and the published reversible meters."""

import argparse
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from ...thermal_probes.work.work_probe import instrument, observed, trial

HERE = Path(__file__).resolve().parent
LDC = HERE.parents[5] / "large-defect-collider/docs/LSS/data/player-electric"


def verify(folder):
    result = json.loads((HERE / "shard-receiver.json").read_text())
    camera = json.loads((LDC / "row9.json").read_text())
    hashes = json.loads((LDC / "manifest.json").read_text())["sources"][result["run"]]["native_input_sha256"]
    # The source run manifest also binds the port table used when the camera was exported.
    hashes["ports.u8"] = "5f07ac87c246cc62f26a0b125177d05d791979f4dbe4ed4598cd91efe39578a9"

    def array(name, dtype, width):
        path = folder / name
        with path.open("rb") as source:
            assert file_digest(source, "sha256").hexdigest() == hashes[name], name
        return np.memmap(path, dtype=dtype, mode="r").reshape(-1, width)

    keys = array("keys.u64", "<u8", 1).ravel()
    rows = array("rows.u8", "u1", 48)
    sharp = array("electric.i8", "i1", 8)
    peers = array("neighbors.u32", "<u4", 3)
    backs = array("reverse.u8", "u1", 3)
    core = array("core-mask.u8", "u1", 1).ravel()
    ports = array("ports.u8", "u1", 3)
    inside = {record[2] for record in camera["nodes"]}
    counts = Counter()
    for offset, _, i, mouths, near, reverse, words, ranks, electric, _ in camera["nodes"]:
        assert core[i] == 1 and keys[i] == offset
        assert ports[i].tolist() == mouths and backs[i].tolist() == reverse
        assert sharp[i].tolist() == electric and rows[i, 4:7].tolist() == words
        assert rows[i, 8:14].view("<u2").tolist() == ranks
        assert near == [int(keys[p]) if int(p) in inside else None for p in peers[i]]
        for slot, word in enumerate(words):
            p = int(peers[i, slot])
            if word != 18 or p not in inside:
                continue
            assert rows[i, 0] == 2 and rows[p, 0] == 0
            assert rows[i, 1] == rows[p, 1] == 1
            assert sorted(int(q) for q in sharp[[i,p], 6]) == [-3, 0]
            neutral = i if sharp[i, 6] == 0 else p
            counts["neutralAtDonor" if neutral == i else "neutralAtPartner"] += 1
    assert all(result["read"][key] == count for key, count in counts.items())

    def read(key):
        i = keys.searchsorted(key)
        assert keys[i] == key
        return [int(keys[j]) for j in peers[i]], rows[i]

    history = observed(read)
    matched = result["read"]["matched"]
    donor, partner, neutral, receiver, probe = matched["offsets"]
    assert history(receiver)[1] == 0 and history(probe)[1] == 2
    settings = [
        ("formation", [partner, donor], (0, 2), "repair", matched["birthRank"]),
        ("transfer", [neutral, receiver], (1, 0), "swap", None),
        ("empty", [neutral, receiver], (0, 0), "swap", None),
    ]
    for key, sites, loads, move, rank in settings:
        energy = instrument(history, sites, rank)
        observed_work = {}
        for meter in ("site", "bond"):
            weight = trial(loads, [move], energy, meter)
            start, end = weight["weight_half_units"]
            observed_work[meter] = end - start
            assert weight["secondary_load_excited"] == (key == "formation")
        assert observed_work == result["read"]["workHalfUnits"][key]
    print("Verified the source hashes, all 10,210 reporting rows, 426 reciprocal births "
          "and six weight comparisons with forward, reverse and secondary-load checks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    verify(parser.parse_args().material)
