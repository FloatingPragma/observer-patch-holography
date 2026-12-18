"""Can receivers 0 and 19 actually collect the witness columns?"""

import json
from hashlib import sha256
import numpy as np
from .witness_reader import FOLDER
from ..chime import sphere, delivery, memory, ticks


def collect(log, raw):
    _, area, slots, signs = memory.chart(log)
    owners = {}
    local = []
    for i, row in enumerate(log["faces"]):
        corners = [v for v in row if owners.setdefault(v, i) == i]
        local.append(
            dict(
                home=i,
                neighbors=log["neighbors"][i],
                corners=row,
                exchange=sphere._codes(log)[i],
                sides=raw["edge"][..., slots[i]] * signs[i],
                served=corners,
                **{k: raw[k][..., corners] for k in ["early", "late", "kick", "rate"]},
            )
        )
    result = []
    for receiver in (0, 19):
        inbox, routes = delivery.receive(log, local, receiver)
        out = {
            k: np.empty_like(raw[k]) for k in ("edge", "rate", "early", "kick", "late")
        }
        side = set()
        covered = set()
        for packet in inbox:
            i = packet["home"]
            if not np.array_equal(sphere._codes(log)[i], packet["exchange"]):
                raise ValueError("load mismatch")
            for slot, j in enumerate(slots[i]):
                reports = packet["sides"][..., slot] * signs[i, slot]
                if j in side and not np.array_equal(reports, out["edge"][..., j]):
                    raise ValueError("inconsistent witness edge")
                side.add(j)
                out["edge"][..., j] = reports
            v = packet["served"]
            if covered.intersection(v):
                raise ValueError("repeated corner")
            covered.update(v)
            for k in ("early", "late", "kick", "rate"):
                out[k][..., v] = packet[k]
        if len(covered) != len(area) or len(side) != out["edge"].shape[-1]:
            raise ValueError("partial packet")
        h = sha256()
        for k, val in out.items():
            if not np.array_equal(raw[k], val):
                raise ValueError("changed column")
            h.update(val.tobytes())
        result.append(
            dict(receiver=receiver, version=routes[-1][1], payload=h.hexdigest())
        )
    return result


def audit():
    log = json.loads((FOLDER.parent / "records/0/home.json").read_text())
    if sphere.settle(0, 1801) != log:
        raise ValueError
    for k, v in json.loads((FOLDER / "homes.json").read_text()).items():
        if log[k] != v:
            raise ValueError("witness mismatch")
    check = {}
    for key in ("1", "2", "3", "off"):
        with np.load(FOLDER / (key + ".npz")) as data:
            raw = dict(data)
        if str(raw["home_sha"]) != log["records_sha256"]:
            raise ValueError("unmatched settlement")
        clocks = ticks.verify(
            {k[6:]: v for k, v in raw.items() if k.startswith("stamp_")},
            4,
            int(key) if key != "off" else 3,
            20,
        )
        check[key] = dict(
            homes=collect(log, raw), clocks=clocks, repetitions=len(raw["early"])
        )
    return check


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
