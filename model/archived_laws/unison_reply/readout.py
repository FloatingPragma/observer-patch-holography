"""Which differences survive a restriction to one home and a survey of its readings?"""

from collections import Counter
import json
from math import log

import numpy as np

from . import forecast, front, prefix, turn


def project(arm, home, end):
    """Local active data only. No imports, roots, future stop or experiment labels."""
    info, tape, h = arm
    if len(h) < end:
        raise ValueError("missing active interval")
    cols = [e for pair, e in forecast.edges(info).items() if home in pair]
    corners = info["faces"][home]
    w = turn.readings(*arm)["words"][:end, home].astype(int)
    return dict(
        home=home,
        corners=corners,
        ballot=info["ballots"][home],
        opening=info["initial_loads"][home],
        neighbors=info["neighbors"][home],
        partners=info["partners"][home],
        stop=info["stop_flags"][: end + 1],
        words=w.tolist(),
        own_before=(w // 27).tolist(),
        own_after=(w // 3 % 3).tolist(),
        orders=tape["lab"][:end, home].tolist(),
        signs=h[:end, home].tolist(),
        meters={k: tape[k][:end, cols].tolist() for k in ("lo", "hi", "close")},
        rate=tape["rate"][:end, corners].tolist(),
    )


def loss_of_word(row):
    return {k: v for k, v in row.items() if k != "words"}


def partition(rows, source, destination):
    """Entropy and derivative when shifting mass between two declared settings."""
    keys = {k: json.dumps(v, sort_keys=True, allow_nan=False) for k, v in rows.items()}
    counts = Counter(keys.values())
    n = len(keys)
    a, b = counts[keys[source]], counts[keys[destination]]
    return dict(
        classes=[[k for k, v in keys.items() if v == label] for label in counts],
        entropy=sum(c / n * log(n / c) for c in counts.values()),
        slope=log(a / b),
    )


def compare(rows, source, destination, slot):
    return {
        name: partition({k: f(v) for k, v in rows.items()}, source, destination)
        for name, f in (
            ("word", lambda x: x["words"][2][slot]),
            ("local", lambda x: x),
            ("survey", loss_of_word),
        )
    }


def actual(arm):
    info, tape, _ = arm
    r = turn.readings(*arm)
    r["gain"] = front._gains(
        front.field.layout(info), r["words"].astype(int), tape["lab"]
    )
    return r


def differences(x, y):
    if len(x) != len(y):
        raise ValueError("different exposure")
    return [[int(t) + 1, *rest] for t, *rest in np.argwhere(x != y).tolist()]


def report():
    data = prefix.load()
    r = {k: actual(v) for k, v in data.items()}
    rows = {k: project(data[k], 16, 3) for k in prefix.MASK}
    # Check each intervention on the actual physical columns, prior to all splits.
    for key, mask in prefix.MASK.items():
        for end, other in (("lo", "hi"), ("hi", "lo")):
            expected = r["none"][end][:3].copy()
            for col in mask[1:] if mask else ():
                expected[2, col] = r["none"][other][2, col]
            np.testing.assert_array_equal(expected, r[key][end][:3])
    check = compare(rows, "10", "both", -1)
    i = data["10"][0]
    ids = sorted(e for pair, e in forecast.edges(i).items() if 16 in pair)
    corners = i["faces"][16]
    a, b = r["10"], r["both"]
    for channel in ("lo", "hi"):
        np.testing.assert_array_equal(a[channel][3, ids], b[channel][3, ids])
    delta = a["rate"][3, corners] - b["rate"][3, corners]
    gap = a["close"][3, ids] - b["close"][3, ids]
    noise = 1 / np.sqrt(front.field.S)
    d4 = dict(
        corners=corners,
        edges=ids,
        rate=delta.tolist(),
        close=gap.tolist(),
        sigma=float(noise),
        corner_distance=float(np.linalg.norm(delta) / noise),
    )
    settings = ("zero", "plus", "minus", "both")
    local = {}
    for home, slot in ((10, 0), (16, 2)):
        for k in settings:
            if r[k]["lab"][2, home, slot] != 11:
                raise ValueError("unmatched contact")
        prefixes = {k: project(data[k], home, 3) for k in settings}
        allrows = {k: project(data[k], home, len(r[k]["loads"])) for k in settings}
        local[str(home)] = dict(
            through3=compare(prefixes, "zero", "both", slot),
            through12=compare(allrows, "zero", "both", slot),
            binary=partition(
                {k: prefixes[k] for k in ("zero", "both")}, "zero", "both"
            ),
            word={k: p["words"][2][slot] for k, p in prefixes.items()},
        )
    joint = partition(
        {k: [project(data[k], home, 3) for home in (10, 16)] for k in settings},
        "zero",
        "both",
    )
    diff = {
        k: {c: differences(r[k][c], r["both"][c]) for c in r[k]} for k in settings[:-1]
    }
    return dict(
        controls=dict(
            words={k: x["words"][2][-1] for k, x in rows.items()},
            through3=check,
            next16=d4,
        ),
        phase=dict(
            local=local,
            joint=joint,
            different=diff,
            sign11={k: int(r[k]["sign"][1, 11]) for k in settings},
        ),
        front=front.analyze(data["9"], data["both"]),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
