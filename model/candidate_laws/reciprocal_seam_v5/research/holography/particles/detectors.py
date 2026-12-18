"""Read the pinned LDC files. Keep only the public settings, charges and counts."""

from dataclasses import dataclass
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path

import numpy as np

from ..receivers import stream
from .exchange import STOPS, TEST

LDC = "bdc6d678ede93b2f9f143dc8f764bf515510fa3f"
PINS = {
    "mass-samples": "956f344cf43e4222f7dcee6117faa4966ab5def794b7531b6060c1141ede4c24",
    "sky": "a9b08506f0ed122e478d7789222a967d2882ead4f1c52bae5687804de6bcec4e",
    "mass-pairs": "ffd874575516b24d321ec003f1a6e6b0f547b99af1cd0967c54b0c90a7f79522",
    "mass-returns": "c1190d582bd93cb9c3729c776c59f895e83be899c34775e881ebdaf9204c05f3",
    "mass-transfer": "0c87b2462ae9220a853a41fd2faa7767c603965e850eb687da57eea14d5987a0",
}
N = np.array([2768, 870, 19077, 2671112, 35377, 35377], dtype=float)
N_TEST = 2**40
COUNT = 46966


def index(root, name):
    folder = Path(root)/"docs/LSS/data/reciprocal_seam_v5/world"
    raw = (folder/(name+".json")).read_bytes().replace(b"\r\n", b"\n")
    if sha256(raw).hexdigest() != PINS[name]:
        raise ValueError(f"Check {name} against Collider {LDC}")
    data = json.loads(raw)
    if (data["campaign"] != "20261216-v5-r13952-02" or data["manifest"] != stream.PIN
            or stream.digest(stream.ROOT/"manifest.json") != stream.PIN):
        raise ValueError("Wrong release or registration")
    return folder, data


def columns(root, name, wanted):
    folder, meta = index(root, name)
    raw = (folder/(name+".csv.gz")).read_bytes()
    if sha256(raw).hexdigest() != meta["sha256"]:
        raise ValueError("Counts differ from the index")
    data = io.BytesIO(gzip.decompress(raw))
    keys = data.readline().decode().strip().split(",")
    if len(set(keys)) != len(keys):
        raise ValueError("Ambiguous columns")
    return np.loadtxt(data, delimiter=",", usecols=[keys.index(k) for k in wanted],
                      max_rows=COUNT, dtype=np.int64), meta


@dataclass(frozen=True)
class Readings:
    charges: np.ndarray
    early: np.ndarray
    held: np.ndarray
    common: np.ndarray
    local: np.ndarray


def read(root):
    opening, src = columns(root, "mass-returns", ["home", "q_thirds", "bg_thirds"]
                           + [f"hit{t}" for t in STOPS])
    test, meta = columns(root, "mass-transfer", ["first_home"]+
                         [f"{k}{t}" for k in ("hit", "common", "local") for t in TEST])
    settings = [(s["after"], s["N"]) for s in src["menu"]["tests"]]
    settings += [(t, src["pair"]["N"]) for t in src["pair"]["stops"]]
    if (settings != list(zip(STOPS, N)) or meta["N"] != N_TEST
            or meta["shifts"] != [{"all": 0, "start": 0}, {"all": .25, "start": 0},
                                 {"all": 0, "start": .001}]
            or tuple(meta["stops"]) != TEST or len(opening) != COUNT
            or len(set(opening[:, 0])) != COUNT or not np.array_equal(opening[:, 0], test[:, 0])):
        raise ValueError("Mismatched homes or detector settings")
    early, trials = opening[:, 3:]/N, test[:, 1:]/N_TEST
    if np.any((early < 0) | (early > 1)) or np.any((trials < 0) | (trials > 1)):
        raise ValueError("Inconsistent hit counts")
    # Discard home IDs after the join. Panel, rank, coordinates, stock labels,
    # measured spectrum, equality codes and published predictions never enter.
    return Readings(opening[:, 1:3], early, *np.hsplit(trials, 3))
