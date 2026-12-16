"""A bounded extraction from the authenticated Level 10 v5 material records."""

import json
from hashlib import sha256
from pathlib import Path
from struct import Struct

from model.candidate_laws.reciprocal_seam_v5.cloud import archive

HERE = Path(__file__).resolve().parent
RUN = "level10"
PIN = "f08c68dc0f6df2f934486bf2461edbc318283a85d58f12522b5bc876b05e7667"
# Addresses are stock X, receiver B, relay Y, source Z, strict partner D.
ROUTES = (
    (1918283, 1918280, 1918281, 1920390, 1918286),
    (2654613, 2654615, 2654646, 2654647, 2654652),
    (4509390, 4509391, 4509385, 4509387, 4509206),
    (14224917, 14224919, 14224950, 14224956, 14224951),
    (12593414, 12593415, 12594697, 12594699, 12594702),
)
RESERVES = (7550, 1737, 619, 2793, 6241, 3356, 3414)
OTHERS = (12593409, 12593413, 12593420)
KEYS = sorted(
    {i for route in ROUTES for i in route}
    | {4 * (route[0] // 4) + k for route in ROUTES for k in range(4)}
    | set(RESERVES)
    | set(OTHERS)
)
LAYOUT = {
    "neighbors.u32": Struct("<3I"),
    "reverse.u8": Struct("3B"),
    "ports.u8": Struct("3B"),
    "rows.u8": Struct("48B"),
    "visits.u8": Struct("12B"),
    "electric.i8": Struct("8b"),
}


def manifest():
    raw = (archive.RECEIPTS / RUN / "manifest.json").read_bytes()
    if sha256(raw).hexdigest() != PIN:
        raise ValueError("Unexpected v5 Level 10 run")
    m = json.loads(raw)
    if m["job"] != archive.JOB or m["run"] != RUN or m["shot"] != 0 or m["passes"] != 1:
        raise ValueError("Run scope")
    return m


def extract(folder):
    """Read from a mounted release. Check every contributing file in full."""
    m = manifest()
    root = Path(folder)
    if sha256((root / RUN / "manifest.json").read_bytes()).hexdigest() != PIN:
        raise ValueError("Mounted run mismatch")
    words = {str(i): {} for i in KEYS}
    for filename, layout in LAYOUT.items():
        key = RUN + "/material/" + filename
        check = m["files"][key]
        h = sha256()
        with (root / key).open("rb") as f:
            while chunk := f.read(4 * 1024 * 1024):
                h.update(chunk)
            if f.tell() != check["bytes"] or h.hexdigest() != check["sha256"]:
                raise ValueError("Wrong " + key)
            for i in KEYS:
                f.seek(i * layout.size)
                words[str(i)][filename] = list(layout.unpack(f.read(layout.size)))
    return {"manifest_sha256": PIN, "job": m["job"], "run": RUN, "owners": words}


def read():
    raw = (HERE / "level10.json").read_bytes()
    if (
        sha256(raw).hexdigest()
        != "5d544a95a353655a0ec9ebde16a21a1e47d52d18e65522412352eb82eb9052f9"
    ):
        raise ValueError("Unrecognized archive excerpt digest")
    doc = json.loads(raw)
    m = manifest()
    if doc["manifest_sha256"] != PIN or doc["job"] != m["job"] or doc["run"] != RUN:
        raise ValueError("Unrecognized excerpt")
    owners = {int(i): word for i, word in doc["owners"].items()}
    if sorted(owners) != KEYS:
        raise ValueError("Wrong owner bank")
    return owners
