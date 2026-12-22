"""Check the full activation prediction with prescribed orders, including the detour."""

from itertools import product
from pathlib import Path
import json
import sys
import numpy as np
from . import relay, settle as s, receipt

DIRECT = relay.EDGES + [(88, 244)]
AROUND = [(164, 232), (232, 304), (304, 307), (88, 304), (88, 244), (164, 244)]
BOOK = {
    arm + "-" + bits: (2, 1612001, arm)
    for arm in ("pp", "pm", "blank")
    for bits in map("".join, product("01", repeat=4 if arm == "pp" else 6))
}


def pin():
    return dict(
        **relay.pin(),
        detour=s.digest(s.HERE / "DETOUR_PLAN.md"),
        three=s.digest(s.HERE / "relay.json"),
    )


def one(job):
    return relay.one(job, DIRECT if job[2].startswith("pp-") else AROUND)


if __name__ == "__main__" and sys.argv[1] == "run":
    s.repeat.generate(*map(Path, sys.argv[2:]), BOOK, pin(), task=one)


def check(job):
    k, dest, active, opening = job
    arm, bits = k.split("-")
    direct = arm == "pp"
    edges = DIRECT if direct else AROUND
    record = relay.verify(
        k, dest, opening, active, book=BOOK, plan=pin, edges=edges, extended=True
    )
    expected = bits in {"0110", "0111", "0100"} if direct else bits == "110010"
    w = np.array(record["words"])
    if expected != bool(s.law.trigger(w)) or abs(record["sign"]) != int(expected):
        raise ValueError("different activation", k, record)
    if record["receipt"] == 52 and not record["hit"]:
        raise ValueError("unmatched reception")
    if expected:
        path = (
            [164, 244, 247 if record["hit"] else 88]
            if direct
            else [164, 232, 304, 88, 244, 164]
        )
        if list(zip(path[:-1], path[1:], strict=True)) != record["transfers"]:
            raise ValueError("wrong path", k, record)
    return k, record


def report(raw, off, dest):
    from concurrent.futures import ProcessPoolExecutor

    source = relay.prefixes(raw, off)
    manifest = receipt.manifest(dest, book=BOOK, pin=pin)
    jobs = [
        (k, dest, v["seals"][0]["active_sha256"], source[k.split("-")[0]])
        for k, v in manifest.items()
    ]
    with ProcessPoolExecutor(max_workers=4) as pool:
        records = dict(pool.map(check, jobs, chunksize=4))
    cones = {}
    for k, v in records.items():
        arm = k.split("-")[0]
        past = v.pop("past")
        if past != cones.setdefault(arm, past):
            raise ValueError("varying cone")
    return dict(
        manifest=json.loads((dest / "manifest.json").read_bytes()),
        cones=cones,
        records=records,
    )


if __name__ == "__main__" and sys.argv[1] == "read":
    print(
        json.dumps(
            report(*map(Path, sys.argv[2:])), separators=(",", ":"), allow_nan=False
        )
    )
