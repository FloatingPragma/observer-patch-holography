"""Compare the three owners' full deliveries and save the local contacts."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from ...unison import observer, versions
from .. import trial_booking
from . import routes, settle

HERE = routes.HERE
TRIP = json.loads((HERE / "routes.json").read_bytes())[settle.KEY]["best"][0]
OWNERS = (494, 506, 500, 0, 1279)


def contact(info):
    mesh = routes.rec.reader.layout(info)
    codes = routes.rec.sphere._codes(info).reshape(mesh.n, -1, 3)

    def local(t, h, p):
        slot = info["partners"][h].index(p)
        code = int(codes[h, t - 1, slot])
        return [code // j % 3 for j in (27, 9, 3, 1)]

    rows, station = [], []
    for i, (t, e, a, b, _) in enumerate(TRIP["moves"]):
        assert sorted([a, b]) == mesh.pair[e].tolist()
        left, right = local(t, a, b), local(t, b, a)
        if left != [right[j] for j in (1, 0, 3, 2)]:
            raise ValueError("unmatched endpoints")
        rows.append(left)
        if i in TRIP["stops"]:
            station.append(left)
        if i + 1 in TRIP["stops"] + [len(TRIP["moves"])]:
            station.append(right)
    return dict(contacts=station, path=rows)


def observations(info, tape, signs):
    moments = {}
    for t, e, h, _ in settle.KNOBS:
        if t > info["passes"]:
            return dict(incomplete=True)
        i = int(routes.rec.reader.layout(info).pair[e, h])
        moments[str(i)] = dict(
            label=t,
            edge=e,
            low=tape["lo"][t - 1, e],
            high=tape["hi"][t - 1, e],
            hand=int(signs[t - 1, i]),
        )
    return dict(
        writes=info["passes"],
        moments=moments,
        **contact(info),
        record=info["records_sha256"],
    )


def base(root):
    info, tape, signs, pins = routes.larger.read(root, "spindle", settle.KEY)
    return info, tape, signs, dict(receipts=pins, **observations(info, tape, signs))


def measure(job):
    target, arm, files, launch, bypass = job
    folder = target / arm
    if any(trial_booking.digest(folder / f) != files[f] for f in trial_booking.FILES):
        raise ValueError("changed branch")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as f, np.load(folder / "versions.npz") as g:
        tape, book = dict(f), dict(g)
    versions.audit(log, tape, book)
    receipts = []
    for h in OWNERS:
        a, b, c, r = observer.delivered(log, tape, book, h, corner_bundle=True)
        if "seed" in a or "lab" in b or set(a["final_loads"]) >= {0, 2}:
            raise ValueError("incomplete or private input")
        if not receipts:
            info, readings, signs = a, b, c
        else:
            if a != info:
                raise ValueError("transaction disagreement")
            np.testing.assert_array_equal(signs, c)
            for k in readings:
                np.testing.assert_array_equal(readings[k], b[k])
        receipts.append(r)
    order = readings["lo"] > readings["hi"]
    n = min(len(order), len(launch))
    flips = np.argwhere(order[:n] != launch[:n]).tolist()
    expected = [
        [t - 1, e]
        for bit, (t, e, _, _) in zip(arm, settle.KNOBS, strict=True)
        if bit == "1" and t <= n
    ]
    for t, e, _, _ in settle.BYPASS[:bypass]:
        if n >= t:
            expected.append([t - 1, e])
    if flips != sorted(expected):
        raise ValueError("unplanned change in assignment signs")
    row = dict(
        receipts=receipts,
        flips=[[t + 1, e] for t, e in flips],
        **observations(info, readings, signs),
    )
    # Retain the complete transaction tape and seals. Original analogue
    # files are kept separately. No synthetic continuation after consent.
    print(arm, row.get("contacts"), flush=True)
    return arm, row


def run(source, target):
    manifest = json.loads((target / "manifest.json").read_bytes())
    info, tape, signs, archive = base(source)
    launch = tape["lo"] > tape["hi"]
    jobs = [
        (
            target,
            arm,
            manifest["arms"][arm]["files"],
            launch,
            len(manifest["knobs"]) - 3,
        )
        for arm in settle.ARMS
    ]
    with ProcessPoolExecutor(max_workers=3) as pool:
        result = dict(pool.map(measure, jobs))
    if archive["record"] != result["000"]["record"]:
        raise ValueError("unchanged transactions differ from archive")
    return dict(release=archive, arms=result)


if __name__ == "__main__":
    data = run(Path(sys.argv[1]), Path(sys.argv[2]))
    (
        HERE
        / ("measurements.json", "control.json", "double.json")[
            sys.argv[3:].count("--bypass")
        ]
    ).write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
