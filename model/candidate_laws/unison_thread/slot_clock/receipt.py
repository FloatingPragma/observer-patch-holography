"""Two active packets and one terminal read on an existing ordinary Thread start."""

import json
from pathlib import Path
import sys

import numpy as np

from ...chime import memory, sphere
from ...unison import versions
from ...unison_weave import law as weave
from .. import law
from ..compass import archive
from ..last_clock import score

HERE = Path(__file__).parent
FILE = HERE / "measurement.json"
KEY, HOME = "L3-1573002", 18


def extract(root):
    case = archive.cases()[KEY]
    folder = root / KEY
    if any(
        archive.digest(folder / file) != value for file, value in case["files"].items()
    ):
        raise ValueError("archive digest mismatch")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as f, np.load(folder / "versions.npz") as g:
        tape, book = dict(f), dict(g)
    roots = law.audit(log, tape, book)
    header, data, signs, seal = law.deliver(log, tape, book, HOME)
    if "seed" in header or seal["active_sha256"] != case["seals"][0]["active_sha256"]:
        raise ValueError("active delivery")
    slots = memory.chart(header)[2][HOME]
    words = sphere._codes(header)[HOME].reshape(-1, 3)
    face, peers = (header[k][HOME] for k in ["faces", "neighbors"])
    writes = []
    for t in (73, 74):
        writes.append(
            dict(
                label=t + 1,
                previous_neighbors=roots[t][peers].tobytes().hex(),
                words=words[t].tolist(),
                lab=data["lab"][t, HOME].tolist(),
                lo=data["lo"][t, slots].tolist(),
                hi=data["hi"][t, slots].tolist(),
                close=data["close"][t, slots].tolist(),
                rate=data["rate"][t, face].tolist(),
                consent=int(header["stop_flags"][t + 1]),
                hand=int(signs[t, HOME]),
            )
        )
    return dict(
        case=KEY,
        manifest=archive.digest(archive.ROOT / "manifest.json"),
        seal=seal,
        sign=int(book["hand"][seal["seal"] - 1, HOME]),
        previous=roots[73][HOME].tobytes().hex(),
        writes=writes,
    )


def read(packet=None):
    """Validate the local suffix against the previously archived owner's commitments."""
    if packet is None:
        packet = json.loads(FILE.read_bytes())
    if packet["case"] != KEY or packet["manifest"] != archive.digest(
        archive.ROOT / "manifest.json"
    ):
        raise ValueError("prepared history")
    f = dict(score.read())[KEY]
    answers = json.loads(score.SIGNS.read_bytes())
    if answers["forecast"] != archive.digest(score.VIEW / "hashes.json") or answers[
        "proofs"
    ] != archive.digest(score.SIGNS.with_suffix(".npz")):
        raise ValueError("changed earlier archive")
    y = np.array([answers["signs"][KEY][str(h)] for h in f["homes"]])
    with np.load(score.SIGNS.with_suffix(".npz")) as src:
        proofs = dict(src)
    score.checks(KEY, f, y, proofs)
    i = int(np.searchsorted(f["homes"], HOME))
    if (f["homes"][i], f["reset"][i], f["stop"], f["seal"][i]) != (HOME, 74, 75, 121):
        raise ValueError("wrong clock")
    seal = dict(
        receiver=HOME,
        first=0,
        last_repair=75,
        last_receipt=120,
        seal=121,
        active_sha256=archive.cases()[KEY]["seals"][0]["active_sha256"],
        local_sha256=proofs[KEY + "-local"][i].tobytes().hex(),
    )
    if seal != packet["seal"] or packet["sign"] != y[i]:
        raise ValueError("wrong terminal read")
    root = bytes.fromhex(packet["previous"])
    for t, row in zip([74, 75], packet["writes"], strict=True):
        peers = bytes.fromhex(row["previous_neighbors"])
        if len(root) != 32 or len(peers) != 96 or row["label"] != t:
            raise ValueError("record reference")

        def col(name, dtype, size):
            return np.asarray(row[name], dtype).reshape(1, size)

        root = versions.hashes(
            np.frombuffer(root, "u1")[None],
            np.frombuffer(peers, "u1")[None],
            col("words", "u1", 3),
            col("lo", "<f8", 3),
            col("hi", "<f8", 3),
            col("rate", "<f8", 12),
            col("close", "<f8", 3),
            col("consent", "u1", 1),
            col("hand", "i1", 1),
            col("lab", "<i4", 3),
        ).tobytes()
    if root != proofs[KEY + "-active"][HOME].tobytes():
        raise ValueError("changed local suffix")
    reset, final = packet["writes"]
    if abs(reset["hand"]) != 1 or final["hand"] or final["words"] != [40] * 3:
        raise ValueError("hand lineage")
    info, _ = archive.inputs(KEY)
    edges, _, slots, _ = memory.chart(info)
    sequence = [info["neighbors"][HOME].index(peer) for peer in final["lab"]]
    pos = slots[HOME, sequence]
    colours = weave.colours(3)
    gate = weave.FACE[np.bitwise_xor.reduce(colours[edges[pos]], axis=1) - 1]
    if gate.tolist() != [0, 1, 5] or not all(peer > HOME for peer in final["lab"]):
        raise ValueError("port order")
    openings = [(final["lo"][j], final["hi"][j]) for j in sequence]
    return openings, float(f["prob"][i, 0])


if __name__ == "__main__":
    result = extract(Path(sys.argv[1]))
    read(result)
    print(json.dumps(result, indent=1, allow_nan=False))
