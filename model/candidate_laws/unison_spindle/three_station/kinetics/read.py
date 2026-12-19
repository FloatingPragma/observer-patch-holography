"""Directional memory from the four original L3 Spindle deliveries."""

from collections import Counter
import json
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np

from ...causal_clock import records
from ...seal_survey import larger
from ...optical_response.sky import round_chart

HERE = Path(__file__).parent
PANEL_ERROR = 0.01 / (5 * 64)
N0 = 1000


def summary(n, yes):
    if not n:
        return dict(n=0, yes=0)
    r = sqrt((n + N0) / 2 * log(sqrt(1 + n / N0) / PANEL_ERROR)) / n
    return dict(
        n=n,
        yes=yes,
        rate=yes / n,
        limits=[max(0, yes / n - r), min(1, yes / n + r)],
        over_favour=-yes * log(1.1) - (n - yes) * log(0.9),
        over_oppose=-yes * log(0.9) - (n - yes) * log(1.1),
    )


def statistics(obs):
    out = {}
    for name, group in obs.items():
        fm, fh, bm, bh = group
        out[name] = dict(
            forward=summary(fm + fh, fm),
            reverse=summary(bm + bh, bm),
            aligned=summary(sum(group), fm + bh),
        )
    return out


def locate(info):
    # Slot stream per home. The public symbol gives own and partner input
    # and output. Only previously committed outputs select the arrival.
    code = records.sphere._codes(info)
    u, v, x = code // 27, code // 9 % 3, code // 3 % 3
    assert np.array_equal(u[:, 1:], x[:, :-1])
    arrival = (u == 1) & (x != 1)
    clash = (u != 1) & (v != 1)
    # An earlier isolated movement is forgotten at the first meeting
    # with any other discrepancy, even on two equal incoming loads.
    active = np.maximum.accumulate(
        np.where(arrival | clash, np.arange(1, code.shape[1] + 1), 0), axis=1
    )
    before = np.zeros_like(active)
    before[:, 1:] = active[:, :-1]
    h, slot = np.nonzero((u != 1) & (before > 0))
    prior = before[h, slot] - 1
    valid = arrival[h, prior]
    h, slot, prior = h[valid], slot[valid], prior[valid]
    ended = clash[h, slot]
    assert np.all(u[h, slot] == x[h, prior])
    exits = int(ended.sum())
    # Units of 1/7. Credit the unresolved potential just before the clash.
    exit_credit = int((1 << ((slot[ended] - prior[ended] - 1) % 3)).sum())
    h, slot, prior = h[~ended], slot[~ended], prior[~ended]
    assert np.all(v[h, slot] == 1)
    # Labelled origin, then normalized spherical directions of the homes.
    peers = np.asarray(info["partners"])
    past, target = peers[h, prior % 3], peers[h, slot % 3]
    f = np.asarray(info["faces"])
    xyz = round_chart(f).xyz[f].sum(axis=1)
    xyz /= np.linalg.norm(xyz, axis=1, keepdims=True)
    cosine = np.sum((xyz[h] - xyz[past]) * (xyz[target] - xyz[h]), axis=1)
    assert np.array_equal(cosine > 0, target != past)
    assert np.all(abs(cosine) > 1e-5)
    advance = cosine > 0
    assert np.array_equal(advance, (slot - prior) % 3 != 0)
    # The actual allocation is used only after choosing the predictor.
    move = x[h, slot] == 1
    kind = u[h, slot].astype(int) - 1
    last = active[:, -1] - 1
    pending = (last >= 0) & (x[:, -1] != 1) & arrival[np.arange(len(code)), last]
    open_count = int(pending.sum())
    open_credit = int((1 << ((code.shape[1] - last[pending] - 1) % 3)).sum())
    # Innovation is +/- 1, 2, 3 for the three cyclic offers.
    phase = (slot - prior - 1) % 3
    change = np.where(move, 1, -1) * np.array([-1, -2, 3])[phase]
    reverse = int((move & ~advance).sum())
    assert change.sum() == 7 * reverse + exit_credit + open_credit - arrival.sum()
    assert int(arrival.sum()) == exits + open_count + int(move.sum())
    counts = dict(
        arrivals=int(arrival.sum()),
        continued=int(move.sum()),
        collision=exits,
        censored=open_count,
        collision_credit=exit_credit,
        stop_credit=open_credit,
        reverse=reverse,
        innovation=int(change.sum()),
        variance=int(change @ change),
    )
    return (h, slot, prior, past, target, advance, move, kind), counts


def groups(obs):
    h, slot, prior, past, target, advance, move, kind = obs
    groups = dict(
        all=np.ones(len(h), bool),
        first=slot - prior == 1,
        vacancy=kind < 0,
        double=kind > 0,
        late=slot // 3 >= 64,
    )
    return {
        k: [
            int((g & (advance == d) & (move == b)).sum())
            for d in (True, False)
            for b in (True, False)
        ]
        for k, g in groups.items()
    }


def control(info, tape, obs):
    h, slot, _, _, target, _, move, kind = obs
    mesh = records.reader.layout(info)
    edge = np.empty_like(info["partners"])
    for i in (0, 1):
        edge[mesh.pair[:, i], mesh.slot[:, i]] = np.arange(len(mesh.pair))
    e = edge[h, slot % 3]
    at = (slot // 3, e)
    delta = tape["lo"][at] - tape["hi"][at]
    assert np.all(delta != 0)
    # A positive opening difference gives the larger output to the lower home.
    decoded = (delta * np.where(h < target, 1, -1) * kind) < 0
    assert np.array_equal(decoded, move)
    return int((decoded == move).sum())


def selected(obs):
    row = json.loads((HERE.parent / "routes.json").read_bytes())["L3-1804"]["best"][0]
    h, slot, prior, past, target, advance, move, kind = obs
    path = row["moves"]
    out = []
    for before, after in zip(path, path[1:]):
        # Include every opportunity until the next selected movement.
        ids = np.flatnonzero(
            (h == after[2]) & (past == before[2]) & (prior // 3 + 1 == before[0])
        )
        assert len(ids) and kind[ids[0]] == -1
        assert move[ids].sum() == 1 and move[ids[-1]]
        assert target[ids[-1]] == after[3] and slot[ids[-1]] // 3 + 1 == after[0]
        out.extend(
            [
                [
                    int(h[i]),
                    int(slot[i] // 3 + 1),
                    int(slot[i] % 3 + 1),
                    int(target[i]),
                    bool(advance[i]),
                    bool(move[i]),
                ]
                for i in ids
            ]
        )
    return out


def lengths(info):
    mesh = records.reader.layout(info)
    chains = records.trace(mesh, records.words(info, mesh))
    left = []
    for chain in chains:
        run = 0
        for j in reversed(range(len(chain))):
            if j + 1 == len(chain) or chain[j][2] == chain[j + 1][3]:
                run = 0
            else:
                run += 1
            left.append((len(chain) - j - 1, run))
    a, b = np.array(left).T
    return {
        str(n): [int((a >= n).sum()), int((b >= n).sum())]
        for n in [0, 1, 2, 5, 10, 20, 50]
    }


def run(root):
    rows = {}
    totals = Counter()
    panel = []
    for key in larger.KEYS:
        info, tape, _, receipts = larger.read(root, "spindle", key)
        obs, counts = locate(info)
        answers = groups(obs)
        panel.append(answers)
        counts["decoded"] = control(info, tape, obs)
        totals.update(counts)
        rows[key] = dict(receipts=receipts, counts=counts, results=statistics(answers))
        survival = lengths(info)
        assert survival["0"][0] == counts["arrivals"]
        assert survival["1"] == [counts["continued"], answers["all"][0]]
        rows[key]["survival"] = survival
        if key == "L3-1804":
            rows[key]["selected"] = selected(obs)
    pooled = {
        g: np.sum([items[g] for items in panel], axis=0).tolist() for g in panel[0]
    }
    rows["pooled"] = dict(counts=dict(totals), results=statistics(pooled))
    rows["pooled"]["survival"] = {
        k: np.sum([rows[name]["survival"][k] for name in larger.KEYS], axis=0).tolist()
        for k in survival
    }
    for row in rows.values():
        v = row["counts"]["variance"]
        row["innovation_limit"] = sqrt(
            2 * (v + N0) * log(sqrt(1 + v / N0) / PANEL_ERROR)
        )
    return rows


if __name__ == "__main__":
    (HERE / "read.json").write_text(
        json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False) + "\n"
    )
