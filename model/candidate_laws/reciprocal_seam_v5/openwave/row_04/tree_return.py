"""One home, two returns. Independent pair calibration and the original World banks."""

import json
from cmath import exp
from math import cos, hypot, sin
from pathlib import Path

import numpy as np

from ..action import pair_spectrum
from . import field_forecast, field_release

FILE = Path(__file__).with_suffix(".json")
UNIT = 10**9
AFTER = (1, 103, 257)


def local(case):
    """Use only the root's neighbourhood, contrast and matched list length."""
    h, k, layers = field_release.layout(case)
    edges = [edge for layer in layers for edge in layer]
    peers = [sum(e) - h for e in edges if h in e]
    assert peers[0] == k
    degrees = tuple(sorted(sum(j in e for e in edges) for j in peers))
    return degrees, len(layers), abs(case["tag_charge"] - case["bg"])


def returns(degrees, layers, q, g, chi, *, scale=1.0):
    """Rates at the second list end with no copy, one home bit or a location copy."""
    d = chi * q * q / 2
    r = hypot(g, d)
    phase = exp(-1j * (g + d))
    a = phase * (cos(r) + 1j * d * sin(r) / r)
    b = phase * (1j * g * sin(r) / r)
    m = len(degrees)
    stay = a ** (2 * m)
    wait = exp(-2j * d * (layers - 1) * scale)
    excursions = [b * b * a ** (m + j - 2) * wait for j in degrees]
    away = sum(excursions)
    return (
        abs(stay + away) ** 2,
        abs(stay) ** 2 + abs(away) ** 2,
        abs(stay) ** 2 + sum(abs(v) ** 2 for v in excursions),
    )


def first_bit(case, limit):
    """One unread yes/no answer at the first contact, compared with no answer."""
    h, _, layers = field_release.layout(case)
    turns = field_release.gates(case)
    n = len(turns[0])
    start = next(i for i, row in enumerate(layers) if any(h in e for e in row))
    split = field_release.launch(case)
    for u in turns[: start + 1]:
        split = u @ split
    home = np.zeros(n, complex)
    home[h] = split[h]
    columns = np.column_stack((home, split - home))
    for u in turns[start + 1 :]:
        columns = u @ columns
    step = np.eye(n, dtype=complex)
    for u in turns:
        step = u @ step
    for age in range(1, limit + 1):
        x, y = columns[h]
        yield age, abs(x + y) ** 2, abs(x) ** 2 + abs(y) ** 2
        columns = step @ columns


def forecast(g, chi, case):
    obs = local(case)
    free, one, full = returns(*obs, g, chi)
    return [
        free,
        one,
        full,
        returns(*obs, g, chi, scale=0)[0],
        returns(*obs, g, -chi)[0],
    ]


def rounded(rates):
    return [round(UNIT * x) for x in rates]


def replay():
    refs = pair_spectrum.calibration(pair_spectrum.observations())
    g, chi = pair_spectrum.fit(*refs)
    source = field_forecast.OUT.read_bytes()
    bank = json.loads(source)
    assert bank["manifest"] == pair_spectrum.pair_window.stream.PIN
    assert bank["trials"] == 2**18 and bank["early_lists"][1] == 2
    entries = []
    for case, rec in zip(field_release.cases(), bank["cases"], strict=True):
        assert case["tag"] == rec["tag"]
        degrees, t, q = local(case)
        values = forecast(g, chi, case)
        counts = []
        for b in rec["branches"]:
            assert b["early"][0][1] == 2 * len(degrees)
            counts.append(round(bank["trials"] * b["rows"]["sharp"]["early"][0][1]))
        windows = []
        for n, p, c in first_bit(case, max(AFTER) + 31):
            if n == 22:
                common = rounded([p, c])
            if len(windows) < len(AFTER) and n >= AFTER[len(windows)] and p > 0.654481:
                windows.append([n, *rounded([p, c])])
        assert len(windows) == len(AFTER)
        entries.append(
            {
                "home": rec["tag"],
                "degrees": list(degrees),
                "layers": t,
                "thirds": q,
                "second": rounded(values),
                "counts": counts,
                "at_22": common,
                "windows": windows,
            }
        )
    return {
        "manifest": bank["manifest"],
        "references": [list(r.homes) for r in refs],
        "unit": UNIT,
        "trials": bank["trials"],
        "second_columns": [
            "free",
            "home_bit_list_one",
            "position_list_one",
            "active_only",
            "opposite_price",
        ],
        "window_start": list(AFTER),
        "late_columns": ["free", "home_bit_first_contact"],
        "entries": entries,
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
