"""Attach one or two charged visitors to six registered neutral holders."""

from hashlib import sha256
import json
from pathlib import Path
from math import pi

import numpy as np

from ...dynamics import Sector
from ..row_27 import guide_scale as guide
from .crossing_bit import INPUTS, WORDS

PRIORITY = Path(__file__).with_name("probe_priority.json")
PIN = "7443c922d9d8fcf5551ec9677c648d51e2c3f8f054916eb5f8b45f6513e63a28"


def registration(mounted=False):
    data = json.loads(guide.OUT.read_text())
    source = json.loads(INPUTS.read_text())
    assert data["manifest"] == source["manifest"]
    extract = json.loads(PRIORITY.read_text())
    if mounted:
        rows = guide.samples(source, guide.ROOT)
        assert rows == data["rows"]
        pr = np.memmap(
            guide.ROOT / "material/rows.u8",
            mode="r",
            dtype="<u2",
            shape=(
                json.loads((guide.ROOT / "manifest.json").read_bytes())["owners"],
                24,
            ),
        )
        assert [[i, *map(int, pr[i, 4:7])] for i, *_ in extract] == extract
    assert (
        sha256(json.dumps(extract, separators=(",", ":")).encode()).hexdigest() == PIN
    )
    order = {j: r for j, *r in extract}
    result = {}
    for s in source["sources"]:
        key = s["entry"]
        rows = data["rows"][key]
        byid = {r[0]: r for r in rows}
        lookup = {r[1]: r for r in rows}
        homes = s["owners"]
        assert homes == data["entries"][key]["owners"]
        entries = {}
        for i, x in enumerate(homes, 1):
            r = lookup[x]
            for j in range(3):
                peer = byid[r[6 + j]]
                slot = r[9 + j]
                assert (
                    r[2] and peer[2] and peer[6 + slot] == r[0] and peer[9 + slot] == j
                )
                t = order[r[0]][j]
                assert 0 < t == order[peer[0]][slot] and r[12 + j] == -peer[12 + slot]
                if peer[1] in homes:
                    k = homes.index(peer[1]) + 1
                    assert abs(k - i) == 1
                elif 2 <= i <= 5:
                    k = 0
                else:
                    continue
                entries[i, k] = [peer[1], t, r[12 + j], r[3 + j]]
        assert [entries[i, i + 1][1] for i in range(1, 6)] == s["priority"]
        result[key] = (homes, entries)
    return result


def open_guide(sheet, sites, labels, field=0):
    """Use fresh zero fields. Nonzero spoke offsets are driven controls."""
    homes, edges = sheet
    guests = [edges[i, 0][0] for i in sites]
    slots = [(i, i + 1) for i in range(1, 6)] + [(i, 0) for i in sites]
    assert len(guests) == len(set(guests)) == len(labels)
    seq = sorted(slots, key=lambda e: edges[e][1])
    links = [(homes[i - 1], edges[i, j][0]) for i, j in seq]
    layout = [*homes, *guests]
    charge = [
        edges[e][2] if field is None else (field if e[1] == 0 else 0) for e in seq
    ]
    s = Sector(links, dict(zip(layout, (*WORDS[0], *labels), strict=True)), charge)

    def locate(word):
        names = dict(zip(layout, (*word, *labels), strict=True))
        return s.words.index(tuple(names[x] for x in s.owners))

    launch = np.zeros((len(s.words), len(WORDS)), complex)
    launch[[locate(w) for w in WORDS], np.arange(len(WORDS))] = 1
    assert np.ptp(s.electric[np.nonzero(launch)[0]]) == 0
    positions = np.array(s.words)[:, [s.owners.index(x) for x in layout]]
    calendar = [[seq[i] for i in layer] for layer in s.layers]
    return s, calendar, launch, positions


def gates(s, price=True):
    """Product of disjoint two-by-two exchanges and the idle electric phases."""
    e = (
        np.asarray(s.fluxes, dtype=float) ** 2 / 108
        if price
        else np.zeros_like(s.fluxes)
    )
    out = []
    g = pi / 4
    for layer in s.layers:
        rows = []
        idle = sorted(set(range(len(s.edges))) - set(layer))
        stay = np.exp(-1j * e[:, idle].sum(axis=1))
        for j in layer:
            swap = s.swaps[j]
            midpoint = (e[:, j] + e[swap, j]) / 2
            d = e[:, j] - midpoint
            w = np.sqrt(g * g + d * d)
            phase = np.exp(-1j * (g + midpoint))
            a = phase * (np.cos(w) - 1j * d * np.sin(w) / w)
            b = phase * 1j * g * np.sin(w) / w
            rows.append((swap, a[:, None], b[:, None]))
        out.append((stay[:, None], rows))
    return out


def advance(gate, x):
    idle, parts = gate
    x = idle * x
    for swap, a, b in parts:
        x = a * x + b * x[swap]
    return x


def effect(x, mask):
    a = x[mask]
    return a.conj().T @ a
