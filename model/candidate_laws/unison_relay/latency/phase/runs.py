"""Full reruns of an ordinary L0 history, with only one preparation phase changed."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np
from ....unison_reply import front, packet
from ... import law
from ...watch import runs as archive
from ..wake import read as wake

HERE = Path(__file__).parent
BOOK, DATA = HERE / "receipts.json", HERE / "changes.npz"


def cases():
    rows = json.loads((wake.HERE / "read.json").read_bytes())["cases"]
    for key, events in rows.items():
        for event in events:
            if "both_away" in event["groups"] and event["later"] > 0:
                for a in event["origins"]:
                    yield f"{key}-{a}", int(key), a


def references():
    for panel in wake.PANELS:
        for key, arm in panel.load():
            i, t, h = arm
            if not len(h):
                continue
            events = wake.events(
                front.field.layout(i), i["initial_loads"], front._words(i), t["lab"]
            )
            event = next((e for e in events if "both_away" in e["groups"]), None)
            if event is not None and event["write"] < len(h):
                for a in event["origins"]:
                    yield f"{key}-{a}", event, a, arm


def pins():
    return dict(
        previous=wake.circle_runs.pins(),
        records=[packet.digest(x.BOOK) for x in wake.PANELS],
        inventory=packet.digest(wake.HERE / "read.json"),
        reader=packet.digest(wake.HERE / "read.py"),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "PLAN.md"),
    )


def execute(job):
    folder, key, seed, a = job
    raw = law.settle(0, seed, folder, phase=(a, np.pi))
    late = law.simulate(0, seed, late=True, phase=(a, np.pi))
    full = packet.full_digest(raw)
    if raw[0] != late[0] or full != packet.full_digest(late):
        raise ValueError("opposite order")
    law.audit(*raw)
    i, t, h, seal = law.deliver(*raw, 0)
    if "seed" in i:
        raise ValueError("seed")
    seals = [seal]
    for who in range(1, 20):
        info, meter, sign, tag = law.deliver(*raw, who)
        if info != i or tag["active_sha256"] != seal["active_sha256"]:
            raise ValueError("disagreement")
        np.testing.assert_array_equal(sign, h, strict=True)
        for k in t:
            np.testing.assert_array_equal(meter[k], t[k], strict=True)
        seals.append(tag)
    return (
        key,
        dict(full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def generate(repo):
    tag = pins()
    keys = [k for k, *_ in references()]
    if len(keys) != 144 or keys != [k for k, *_ in cases()]:
        raise ValueError("panel")
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for key, row, tape in pool.map(execute, [(folder, *c) for c in cases()]):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in tape.items()})
    if tag != pins():
        raise ValueError("acquisition changed")
    packet.save(BOOK, DATA, dict(**tag, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def load():
    yield from archive.deliveries(BOOK, DATA, pins(), cases())


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
