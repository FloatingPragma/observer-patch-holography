"""Joint transverse signals on the measured neutral launch at fork 204."""

import argparse
import json
from collections import defaultdict
from itertools import pairwise, product
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from ..returns import prefix

s = prefix.s
law = s.dynamics
HERE = Path(__file__).resolve().parent
CABD = s.SITES[5:9]
ROADS = {"C": (731, 728, 548, 580, 568), "D": (782, 783, 781, 778, 757)}
CONTROL = (782, 783, 781, 773, 762)
SOURCE = tuple(pairwise(CABD))
SEATS = ("AC", "AB", "BD", "guide")
CLOCK = 5


def read():
    src = s.read()
    ruler = prefix.ruler()
    assert all(p == 1 / 4 for p in prefix.branch().values())
    extract = json.loads((s.HERE / "sites.json").read_bytes())
    off = s.SHORT - extract["base"]
    rows = {r[0] - off: r for r in extract["rows"]}
    offers = defaultdict(dict)
    # Read reciprocal incoming loads, initial colours and electric increments.
    for h, row in rows.items():
        b = bytes.fromhex(row[3])
        for slot, (peer, k) in enumerate(s.lens.links(row).items()):
            if k:
                rec = b[4 + slot]
                offers[k][h] = (peer - off, rec & 3, (rec >> 2) & 3, row[5][slot])
            else:
                assert row[5][slot] == -128
    labels = {h: {row[4]} for h, row in rows.items()}
    links = {}
    for k, batch in sorted(offers.items()):
        for h, (j, a, b, f) in batch.items():
            if j in rows:
                assert batch[j] == (h, b, a, -f)
                links[h, j] = (k, f)
                if j < h:
                    continue
            # Ignore unavailable earlier history beyond the extraction. This
            # enlarges the projected label set. Singletons remain decisive.
            choices = [
                t
                for x, y in product(labels[h], labels.get(j, range(7)))
                if law.LOADS[x] == a and law.LOADS[y] == b
                for t in law.write(x, y)
                if t.flux == f
            ]
            assert choices
            labels[h] = {t.left for t in choices}
            if j in labels:
                labels[j] = {t.right for t in choices}
    for h, row in rows.items():
        labels[h] = {x for x in labels[h] if law.LOADS[x] == bytes.fromhex(row[3])[1]}
        assert labels[h]
    assert (779, 778) not in links
    keys = sorted({*CABD, 733, 756, *ROADS["C"], *ROADS["D"], *CONTROL})
    assert all(len(labels[h]) == 1 for h in keys)
    words = {h: next(iter(labels[h])) for h in keys}
    assert [words[h] for h in (*CABD, 733, 756)] == [0, 0, 0, 4, 5, 6]
    assert [words[h] for h in ROADS["C"][1:]] == [0, 2, 1, 4]
    assert [words[h] for h in ROADS["D"][1:]] == [1, 1, 3, 4]
    assert [words[h] for h in CONTROL[1:]] == [1, 1, 5, 3]
    assert prefix.RULER[3] == 568 and prefix.RULER[6] == 757
    # The two cross links agree in every supplied placement.
    delta = []
    for view, step, offset in zip(
        s.lens.ldc({r[0]: r for r in rows.values()})["views"],
        src["directions"],
        ruler["placements_shift"],
        strict=True,
    ):
        diff = np.array(offset) - 2 * np.array(step)
        for path in ROADS.values():
            assert np.array_equal(
                np.array(view[s.SHORT + path[-1]]) - view[s.SHORT + path[0]], diff
            )
        assert np.any(np.cross(diff, step) != 0)
        delta.append(diff.tolist())
    return (
        words,
        links,
        {
            "manifest": src["manifest"],
            "source_receipt": src["source_receipt"],
            "sites": s.PIN,
            "home_base": s.SHORT,
            "terminal_labels": words,
            "guide_minus_launch_versions": (np.array(ruler["offset"]) - 2).tolist(),
            "guide_minus_launch_in_28_views": delta,
        },
    )


def registration(road, links, live=True):
    keys = (*SOURCE, *pairwise(road)) if live else tuple(pairwise(road))
    return sorted(keys, key=lambda e: links[e][0])


def launch(road, words, links, h, signal, live=True):
    # Only the selected primary branch and independent remote switch are varied.
    labels = {t: words[t] for t in road}
    labels[road[-1]] = signal
    for i in CABD:
        if live or i == road[0]:
            labels[i] = 4 * int(i == h)
    edges = registration(road, links, live)
    return law.Sector(edges, labels, [links[e][1] for e in edges])


def layer(t, active):
    # Remove the initial row energy as an overall diagonal. Active swaps
    # act on disjoint links, so the remaining two-state blocks factor.
    g = np.pi / 4
    blocks = []
    for k in active:
        perm = t.swaps[k]
        d = (t.electric - t.electric[perm]) / 2
        a = np.sqrt(g * g + d * d)
        stay = np.cos(a) - 1j * d * np.sin(a) / a
        hop = 1j * g * np.sin(a) / a
        fixed = perm == np.arange(len(perm))
        stay[fixed] = np.exp(1j * g)
        hop[fixed] = 0
        phase = np.exp(1j * (d - g))
        blocks.append((perm, phase * stay, phase * hop))
    return blocks


def generator(t, active):
    # Independent sparse reconstruction for the full coherent step.
    n = len(t.words)
    g = np.pi / 4
    op = diags(t.electric + len(active) * g, format="csr")
    for k in active:
        op -= csr_matrix((np.full(n, g), (np.arange(n), t.swaps[k])), shape=(n, n))
    return -1j * op


def readouts(t, road, live=True):
    """Dimensions are receiver, appointment, observable and presence of monitoring."""
    sites = (*CABD, road[-1]) if live else (road[-1],)
    words = np.array(t.words)[:, [t.owners.index(h) for h in sites]]
    obs = np.stack((words == 4, np.array(law.Q)[words] == 0)).astype(float)
    if live:
        det = np.concatenate((obs[:, :, :3] + obs[:, :, 1:4], obs[:, :, 4:]), axis=2)
    else:
        det = obs
    keys = (*SOURCE, road[-2:]) if live else (road[-2:],)
    events = [[] for _ in keys]
    v = t.launch()
    direct = v.copy()
    m = abs(v) ** 2
    layers = [(group, layer(t, group), generator(t, group)) for group in t.layers]
    for _ in range(CLOCK):
        for group, blocks, op in layers:
            for perm, r, d in blocks:
                v = r * v + d * v[perm]
                m = abs(r) ** 2 * m + abs(d) ** 2 * m[perm]
            v *= np.exp(-1j * t.electric)
            direct = expm_multiply(op, direct)
            assert np.max(abs(v - direct)) < 3e-13
            assert abs(sum(m) - 1) < 3e-13
            for j, key in enumerate(keys):
                if t.edges.index(key) in group:
                    events[j].append(det[:, :, j] @ np.stack((abs(v) ** 2, m)).T)
    return np.array(events)


def first_access(t, road, remote):
    """Causal support in each receiving pair's own visits."""
    touched = {road[-1]} if remote else set(CABD)
    keys = SOURCE if remote else (road[-2:],)
    first = [None] * len(keys)
    for n in range(1, CLOCK + 1):
        for group in t.layers:
            for k in group:
                e = t.edges[k]
                if touched.intersection(e):
                    touched.update(e)
                if e in keys and e[0] in touched and first[keys.index(e)] is None:
                    first[keys.index(e)] = n
    assert None not in first
    return first


def decimal(x):
    out = np.around(x, 11)
    return np.where(out == 0, 0.0, out).tolist()


def mean_slope(arm):
    return (arm[0] + arm[1]) / 2, arm[1] - arm[0]


def shape(arms, start, k):
    windows = arms[:, start - 1 : start - 1 + k]
    assert np.min(windows) > 0.005
    p, dp = mean_slope(windows)
    ticks = np.arange(start, start + k)
    mean = ticks @ p / p.sum()
    return mean, (ticks - mean) @ dp / p.sum()


def observe(road, words, links):
    t = launch(road, words, links, CABD[-1], 4)
    first = first_access(t, road, True)
    outward = first_access(t, road, False)[0]
    # All four mobile starts, alternatives held on separate copies.
    bank = np.stack(
        [
            [readouts(launch(road, words, links, h, q), road) for q in (0, 4)]
            for h in CABD
        ]
    )
    arms = bank.reshape(2, 2, *bank.shape[1:]).mean(axis=1)
    natural = arms[:, 1, -1]
    _, out = mean_slope(natural)
    assert max(abs(out[: outward - 1]).ravel()) < 1e-12
    assert max(abs(out[:, 1, 1])) < 1e-12
    assert abs(out[outward - 1, 1, 0]) > 1e-6
    assert abs(out[outward - 1, 0, 1]) > 0.025
    single = bank[:, 1, :3] - bank[:, 0, :3]
    assert np.max(np.ptp(single[:, :, :, 0, 1], axis=0)) < 1e-12
    assert np.max(abs(single[:, :, :, 1, 1])) < 1e-12
    response = arms[:, 1, :3, :, 0] - arms[:, 0, :3, :, 0]
    windows = {}
    for count in (2, 3):
        entries = []
        for i, n in enumerate(first):
            val = response[:, i]
            assert np.max(abs(val[:, : n - 1])) < 1e-12
            assert np.min(val[:, n - 1]) > 0.005
            mean, slope = shape(val[:, :, 0], n, count)
            _, sharp = shape(val[:, :, 1], n, count)
            assert abs(sharp) < 1e-12
            entries.append((mean, slope))
        windows[str(count)] = decimal(entries)
    return {
        "path": road,
        "edges_rank_flux": [[*e, *links[e]] for e in t.edges],
        "layers": t.layers,
        "guide_first": outward,
        "guide_natural_slope": decimal(out),
        "source_first": first,
        "windows_mean_and_slope": windows,
        "source_probe_arms": decimal(response),
        "terminal_readings": decimal(bank),
    }


def control(words, links):
    data = []
    for h in [None, CONTROL[0]]:
        t = launch(CONTROL, words, links, h, 3, False)
        data.append(readouts(t, CONTROL, False)[0])
    diff = data[1] - data[0]
    assert np.max(abs(diff[:, 1])) < 1e-12
    assert np.min(diff[2, 0]) > 0.06
    return {"path": CONTROL, "neutral_switch_slope": decimal(diff)}


def obstruction(paths, k):
    p, q = (np.array(d["windows_mean_and_slope"][str(k)])[:, 1] for d in paths)
    target = np.array([2 / 3, 0, -2 / 3])
    a = np.cross(p, q)
    assert min(p[1], q[1]) > 0.02
    assert min(p[0], -q[2]) > 0.008
    lower = abs(a @ target) / np.linalg.norm(a, ord=1)
    assert lower > 0.001
    return {"cross": decimal(a), "minimum_max_error": round(float(lower), 9)}


def collect():
    words, links, reg = read()
    a, b = [observe(road, words, links) for road in ROADS.values()]
    return {
        "registration": reg,
        "terminal_axes": [
            "primary C,A,B,D",
            "guide 0,4",
            "AC,AB,BD,guide",
            "appointment 1..5",
            "neutral 4,charge zero",
            "unmarked,sharp",
        ],
        "clock": "Each detector's own pair visits, one receiver and appointment per free copy.",
        "C": a,
        "D": b,
        "control": control(words, links),
        "linear_calibration": {str(k): obstruction([a, b], k) for k in (2, 3)},
    }


def render():
    return json.dumps(collect(), indent=2) + "\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    path = HERE / "signals.json"
    text = render()
    if args.write:
        path.write_text(text)
    assert path.read_text() == text
    print("Matched v5 signals, transpose and signed calibration checked.")
