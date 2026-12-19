"""Independent check of the fixed-transfer ballot comparison.

Run as a module with the directory containing 'all' and 'ballot'. Replay
uses the seed and the two ballot preparations solely to check custody.
All reported measurements come from received records on the held panel.
"""

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import fsum, log
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import json
import sys

import numpy as np

from ...unison import versions
from ...unison_shuttle import law as shuttle
from .. import law
from . import audit as a, packet

HERE = Path(__file__).parent
SEED = 1591014
PANEL = ("all", "ballot")
RECEIVERS = (0, 79, 47, 11)
EDGES = a.EDGES
PROBES = [(47, 45), (11, 10)]
SETS = {h: sorted(a.edge(h, k) for k in a.GRAPH[h]) for h, _ in PROBES}
KEYS = [f"{SEED}_1_{arm}_{mask:02d}" for mask in range(64) for arm in a.ARMS]


def ballot(seed):
    g = np.random.default_rng(seed)
    g.integers(7, size=80)
    values = g.permutation(80)
    inside = set(np.flatnonzero(a.CAPS.any(0)))
    groups = [
        {47, 11},
        set(a.EDGES[a.SIDE].flat) - inside,
        {45, 10},
        inside,
        {46, 44, 9, 8},
        set(range(80)),
    ]
    order = sorted(
        range(80),
        key=lambda h: (next(i for i, v in enumerate(groups) if h in v), -values[h]),
    )
    return 79 - np.argsort(order)


BALLOTS = [ballot(s) for s in (SEED, 1591006)]
TAG = min(
    (i, j)
    for i, j in map(tuple, EDGES)
    if (BALLOTS[0][i] < BALLOTS[0][j]) != (BALLOTS[1][i] < BALLOTS[1][j])
)


def replay(arm, mask, ranking):
    """Use native sign controls and a second legal order. Keep every normal draw."""
    initial = a.design(1, arm)[0]

    class Start(np.random.Generator):
        def integers(self, *args, **kwargs):
            super().integers(*args, **kwargs)
            return np.choose(initial, [0, 1, 6])

        def permutation(self, n):
            super().permutation(n)
            return ranking.copy()

    def start(seed):
        if seed != SEED:
            raise ValueError("unexpected start")
        shuttle.np = np
        return Start(np.random.PCG64(SEED))

    # A separate custody stream specifies native swaps without looking
    # at any actual contact or replacing either value of the offer.
    g = np.random.default_rng(SEED)
    g.integers(7, size=80)
    g.permutation(80)

    def swaps(t, pairs, ids, loads):
        if t >= 2:
            return None
        raw = g.normal(size=(2, len(EDGES)))
        g.normal(size=(42, 4))
        g.normal(size=len(EDGES))
        change = np.zeros(len(EDGES), bool)
        for j, (h, b) in enumerate(PROBES):
            for i, e in enumerate(SETS[h]):
                if t == 0 and e == a.edge(h, b):
                    continue
                flag = (
                    (a.A[e] == h) == (j == 0)
                    if t == 0
                    else ((mask >> (3 * j + i)) & 1) == 1
                )
                change[e] = (raw[0, e] > raw[1, e]) != flag
        return "swap", change

    with (
        versions.active_reads(law.trigger),
        patch.object(
            shuttle, "np", SimpleNamespace(random=SimpleNamespace(default_rng=start))
        ),
    ):
        return law._tag(*shuttle.simulate(1, SEED, 0, late=True, offer_order=swaps))


def opened(job):
    path, meta, key, j, head, reply = job
    _, _, arm, bits = key.split("_")
    for name, digest in meta["files"].items():
        if sha256((path / name).read_bytes()).hexdigest() != digest:
            raise ValueError("wrong raw files")
    log = json.loads((path / "home.json").read_bytes())
    with np.load(path / "pass.npz") as f, np.load(path / "versions.npz") as v:
        tape, book = dict(f), dict(v)
    if log["passes"] != meta["writes"] or log["strict_repairs"] != 11:
        raise ValueError("changed stopping")
    alt, again, check = replay(arm, int(bits), BALLOTS[j])
    if alt != log:
        raise ValueError("replay changed the journal")
    for x, y in ((again, tape), (check, book)):
        if x.keys() != y.keys():
            raise ValueError("missing column")
        for field in x:
            np.testing.assert_array_equal(x[field], y[field], strict=True)
    law.audit(log, tape, book)
    labels = []
    for h, ref in zip(RECEIVERS, meta["seals"], strict=True):
        data = law.deliver(log, tape, book, h)
        info, record, hands, seal = data
        if seal != ref or "seed" in info or seal["receiver"] != h:
            raise ValueError("wrong receipt")
        labels.append(seal["seal"])
        if h == 0:
            primary = data
        elif primary[0] != info or primary[3]["active_sha256"] != seal["active_sha256"]:
            raise ValueError("different record")
    info, record, hands, seal = primary
    n = info["passes"]
    if labels != [n + 12] * 4 or not np.array_equal(info["ballots"], BALLOTS[j]):
        raise ValueError("incorrect seal or ballot")
    words = a.sphere._codes(info).reshape(80, n, 3).transpose(1, 0, 2).astype(int)
    for t, view in enumerate((head, reply)):
        np.testing.assert_array_equal(view["words"], words[t])
        for col in ("lab", "close") if t == 0 else ("lab", "lo", "hi"):
            np.testing.assert_array_equal(view[col], record[col][t])
    np.testing.assert_array_equal(head["initial"], info["initial_loads"])
    np.testing.assert_array_equal(head["ballot"], info["ballots"])
    prediction = a.before(head, 1, arm)
    observed, move = a.observed(reply)
    if observed != int(bits) or tuple(prediction[observed]) != move:
        raise ValueError("wrong release")
    for i, (h, _) in enumerate(PROBES):
        slots = sorted(a.GRAPH[h], key=Counter(prediction[:, i]).get, reverse=True)
        if list(record["lab"][1, h]) != slots:
            raise ValueError("wrong release order")
    slots = np.argmax(record["lab"][:, a.A, :] == a.B[None, :, None], axis=2)
    code = np.take_along_axis(words[:, a.A, :], slots[:, :, None], axis=2)[:, :, 0]
    gain = code // 3 % 3 - code // 27
    loads = words[:, :, 2] // 3 % 3
    if not np.allclose(
        loads,
        np.asarray(info["initial_loads"]) + gain.cumsum(axis=0) @ a.D,
        rtol=0,
        atol=0,
    ):
        raise ValueError("misaligned gains")
    signs = hands[:n]
    fields = dict(
        **record,
        word=code,
        gain=gain,
        loads=loads,
        winner=record["lo"] > record["hi"],
        hand=signs,
        ask=signs != 0,
    )
    cap_signs = a.CUT @ gain[0]
    if not np.all(abs(cap_signs) == 5):
        raise ValueError("cap mismatch")
    side = (
        1
        if (info["ballots"][TAG[0]] < info["ballots"][TAG[1]])
        == (BALLOTS[0][TAG[0]] < BALLOTS[0][TAG[1]])
        else -1
    )
    report = ("".join("m" if x < 0 else "p" for x in cap_signs), observed, side)
    if report != (arm, int(bits), 1 - 2 * j):
        raise ValueError("ambiguous exterior")
    return fields, report, move, labels[0]


def census(labels, scores, certificate):
    sizes = Counter(labels)
    counts = Counter()
    for label, s in zip(labels, scores, strict=True):
        counts[label] += s
    positive = 1
    negative = 1
    for x, s in zip(labels, scores, strict=True):
        if s == 1:
            positive *= sizes[x]
        else:
            negative *= sizes[x]
    ratio = Fraction(positive, negative)
    ds = fsum(-s * log(sizes[x]) for x, s in zip(labels, scores, strict=True)) / 512
    h = fsum(log(512 / sizes[x]) for x in labels) / 512
    k = fsum(log(sizes[x]) for x in labels) / 512
    bins = json.loads(json.dumps([[x, sizes[x], counts[x]] for x in sorted(sizes)]))
    if (
        certificate["bins"] != bins
        or len(bins) != certificate["cells"]
        or (ratio.numerator, ratio.denominator)
        != (certificate["numerator"], certificate["denominator"])
    ):
        raise ValueError("wrong partition")
    np.testing.assert_allclose(
        [h, k, ds, -ds],
        [certificate[x] for x in ("S", "K", "dS", "dK")],
        rtol=0,
        atol=1e-13,
    )
    return dict(
        cells=len(bins), dS=ds, numerator=ratio.numerator, denominator=ratio.denominator
    )


def first_difference(x, y):
    n = min(len(x), len(y))
    mismatch = x[:n] != y[:n]
    if not np.any(mismatch):
        return None
    return np.unravel_index(mismatch.argmax(), mismatch.shape)


def paired(job):
    key, original, alternative = job
    left, right = opened(original), opened(alternative)
    u, v = left[0], right[0]
    if left[2] != right[2]:
        raise ValueError("different first move")
    first = {}
    for name, x in u.items():
        y = v[name]
        at = first_difference(x, y)
        if at is not None:
            row = dict(
                write=int(at[0]) + 1,
                key=key,
                index=[int(i) for i in at[1:]],
                values=[x[at].item(), y[at].item()],
            )
            if name in ("gain", "word", "lo", "hi", "close", "winner"):
                row["edge"] = EDGES[at[1]].tolist()
            first[name] = row
        else:
            first[name] = None
    if first["winner"] is not None:
        raise ValueError("different coin")
    for name in ("gain", "loads", "close", "lo", "hi", "rate"):
        if first[name] and first[name]["write"] < (3 if name in ("lo", "hi") else 2):
            raise ValueError("different controlled source")
    if first["gain"] is None:
        return left[1:], right[1:], first, None
    t = first["gain"]["write"] - 1
    edges = np.flatnonzero(u["gain"][t] != v["gain"][t])
    delta = u["loads"][t - 1, a.A] - u["loads"][t - 1, a.B]
    score = delta * u["close"][t - 1] - abs(delta) / 2
    neutral = edges[score[edges] == 0]
    nz = len(neutral)
    box = dict(total=len(edges), ties=nz)
    if nz:
        e = int(neutral[0])
        i, j = EDGES[e]
        profiles = []
        for record in (u, v):
            order = record["lab"][t, i].tolist()
            ids = [a.edge(i, r) for r in order]
            profiles.append(
                dict(
                    order=order,
                    score=score[ids].tolist(),
                    word_at_lower=record["word"][t, ids].tolist(),
                    gain_at_home=(
                        np.where(i == a.A[ids], 1, -1) * record["gain"][t, ids]
                    ).tolist(),
                )
            )
        box["sample"] = dict(
            key=key,
            write=t + 1,
            edge=e,
            ends=[int(i), int(j)],
            opening=u["loads"][t - 1, [i, j]].tolist(),
            lower_wins=bool(u["winner"][t, e]),
            profiles=profiles,
        )
    return left[1:], right[1:], first, box


def report(root):
    raw = (HERE / "ballot.json").read_bytes()
    expected = json.loads(raw)
    if sha256((HERE / "BALLOT_PLAN.md").read_bytes()).hexdigest() != expected["plan"]:
        raise ValueError("different preregistration")
    if (
        list(TAG) != expected["ballot"]
        or bool(BALLOTS[0][TAG[0]] < BALLOTS[0][TAG[1]]) != expected["first_lower"]
    ):
        raise ValueError("wrong rank indicator")
    jobs = defaultdict(list)
    free = packet.read("free")
    for j, section in enumerate(PANEL):
        head, reply = packet.read(section), packet.read(section, True)
        np.testing.assert_array_equal(
            BALLOTS[j], free[f"{(SEED, 1591006)[j]}_1_pp"]["ballot"]
        )
        p = root / section
        data = (p / "manifest.json").read_bytes()
        if (
            data != (HERE / "view" / section / "manifest.json").read_bytes()
            or sha256(data).hexdigest() != expected["manifests"][section]
        ):
            raise ValueError("wrong manifest")
        cases = json.loads(data)["cases"]
        if {k for k in cases if k.startswith(f"{SEED}_1_")} != set(KEYS):
            raise ValueError("incomplete cases")
        for key in KEYS:
            jobs[key].append((p / key, cases[key], key, j, head[key], reply[key]))
    support = set()
    labels = []
    scores = []
    moves = []
    details = []
    firsts = defaultdict(Counter)
    earliest = {}
    changed = Counter()
    examples = []
    totals = Counter()
    min_length = 10**8
    with ProcessPoolExecutor(max_workers=3) as pool:
        for x, y, prefix, zeros in pool.map(
            paired, [(k, *jobs[k]) for k in KEYS], chunksize=2
        ):
            for section, (setting, move, tick) in zip(PANEL, (x, y), strict=True):
                support.add(setting)
                arm, _, side = setting
                scores.append(side * (1 if arm[0] != arm[1] else -1))
                labels.append(tick)
                moves.append(move)
                details.append((side, tick))
                totals[section] += tick - 12
                min_length = min(min_length, tick - 12)
            changed["seals"] += int(x[2] != y[2])
            for field, row in prefix.items():
                k = row["write"] if row else 0
                firsts[field][k] += 1
                if k and (field not in earliest or k < earliest[field]["write"]):
                    earliest[field] = row
            if zeros:
                changed["pairs_with_changed_gains"] += 1
                changed["pairs_with_zero_score_change"] += int(zeros["ties"] > 0)
                changed["pairs_with_only_zero_score_changes"] += int(
                    zeros["ties"] == zeros["total"]
                )
                changed["changed_edges"] += zeros["total"]
                changed["zero_score_edges"] += zeros["ties"]
                if "sample" in zeros:
                    examples.append(zeros["sample"])
    if support != set(product(a.ARMS, range(64), (-1, 1))) or sum(scores) != 0:
        raise ValueError("wrong stock")
    if (
        totals != expected["active_writes"]
        or changed["seals"] != expected["changed_seal"]
    ):
        raise ValueError("wrong time")
    if expected["changed_first"] != 0 or expected["changed_gain_on_two"] != sum(
        firsts["gain"][k] for k in (1, 2)
    ):
        raise ValueError("changed early probe")
    dmean = sum(s * t for s, t in zip(scores, labels, strict=True)) / 512
    if dmean != expected["dMean"]:
        raise ValueError("changed clock response")
    census_outputs = {
        name: census(rows, scores, expected[name])
        for name, rows in (
            ("clock", labels),
            ("destinations", moves),
            ("with_ballot", details),
        )
    }
    prefix = {}
    for field, counts in firsts.items():
        first = earliest.get(field)
        prefix[field] = dict(
            common_writes=min(min_length, first["write"] - 1) if first else min_length,
            first=first,
            first_failure_counts={str(k): counts[k] for k in sorted(counts) if k},
            equal_through_shorter=counts[0],
        )
    return dict(
        reference_sha256=sha256(raw).hexdigest(),
        manifests=expected["manifests"],
        replayed=len(labels),
        receivers=RECEIVERS,
        writes=totals,
        shortest_active_length=min_length,
        ballot_edge=[int(h) for h in TAG],
        dMean=dmean,
        census=census_outputs,
        prefix=prefix,
        at_first_gain_difference=changed,
        example=min(examples, key=lambda x: x["write"]) if examples else None,
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1, allow_nan=False))
