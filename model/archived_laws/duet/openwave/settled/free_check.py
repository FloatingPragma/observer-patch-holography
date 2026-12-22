"""The first freely approved face at 7 and a later refused 7→17 offer.

No simulator imports. Read the 576 records by home-local version and
price, and independently prove lower bounds for the registered scores.
"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
import gzip
import json
from pathlib import Path

from itertools import pairwise

HERE = Path(__file__).resolve().parent
PULSE = HERE.parent / "row_04/reserve_pulse.json.gz"
SHA = "d701b25e7b42d9d9d0717b35c176479659b748cb989ecef9a085510759f2e5db"
H = range(20)


def contacts():
    packed = PULSE.read_bytes()
    assert sha256(packed).hexdigest() == SHA
    payload = json.loads(gzip.decompress(packed))["actual"]
    edges, faces = {}, {}
    tapes = [set() for _ in H]
    for k, row in enumerate(payload["journal"]):
        sites = tuple(row["homes"])
        code = row["index"]
        table = faces if row["kind"] == "face" else edges
        assert table.setdefault(code, sites) == sites
        for i in sites:
            tapes[i].add(k)
    assert len(set(edges.values())) == 30 and len(set(faces.values())) == 12
    adj = [set() for _ in H]
    for i, j in edges.values():
        assert i < j
        adj[i].add(j)
        adj[j].add(i)
    assert all(len(n) == 3 for n in adj)
    for _ in range(payload["delivery_versions"]):
        tapes = [tapes[i].union(*(tapes[j] for j in adj[i])) for i in H]
    assert all(len(t) == len(payload["journal"]) for t in tapes)
    return (
        tuple(tuple(sorted(n)) for n in adj),
        tuple(sorted(edges.values())),
        [set(faces[k]) for k in range(12)],
    )


def transfers(path):
    return {(min(i, j), max(i, j)): 1 if j < i else -1 for i, j in pairwise(path)}


def face_chains(adj, edges, faces):
    cycles = []
    dual = {0}
    for _ in faces:
        dual |= {
            k for k, f in enumerate(faces) if any(len(f & faces[j]) == 2 for j in dual)
        }
    assert len(dual) == 12
    for f in faces:
        assert len(f) == 5 and all(len(f.intersection(adj[h])) == 2 for h in f)
        walk = [min(f)]
        for j in range(4):
            walk.append(min(f.intersection(adj[walk[-1]]).difference(walk)))
        assert walk[0] in adj[walk[-1]]
        cycles.append(transfers(walk + walk[:1]))
    assert all(sum(e in c for c in cycles) == 2 for e in edges)
    return cycles


DATA = HERE / "free.json.gz"
PIN = "2c9bb4161a3adf656a8cdbd812ba59b3c3c44179ab13a5af95ab875ea0e2f2bb"


def geometry():
    adj, edges, faces = contacts()
    loops = face_chains(adj, edges, faces)
    assert adj[7] == (4, 16, 17) and 7 not in faces[0] and {7, 17} <= faces[10]
    result = {}
    for sign in (-1, 0, 1):
        e = Counter(transfers((8, 3, 4, 7)))
        for edge, s in transfers((2, 1, 0)).items():
            e[edge] += s * sign

        def curls(h):
            return [sum(h[edge] * d for edge, d in c.items()) for c in loops]

        def at7(h):
            return [h[(4, 7)], h[(7, 16)], h[(7, 17)]]

        start = curls(e)
        assert at7(e) == [-1, 0, 0]
        assert [i for i, d in enumerate(start) if abs(d) > 2] == (
            [0, 10] if sign == -1 else [10]
        )
        outcomes = {}
        for i, d in enumerate(start):
            if abs(d) <= 2:
                continue
            assert abs(d) == 3
            h = e.copy()
            for k, s in loops[i].items():
                h[k] -= (1 if d > 0 else -1) * s
            assert max(map(abs, curls(h))) <= 2
            assert at7(h) == ([-1, 0, 0] if i == 0 else [0, 0, 1])
            outcomes[str(i)] = dict(edges=at7(h), contrasts=curls(h))
        result[str(sign)] = dict(initial=start, after=outcomes)
    return result


def bounds():
    D = 10**12
    root = 2236067977499
    assert root**2 < 5 * D**2 < (root + 1) ** 2

    def estimate(x, n):
        assert 0 <= x <= 1
        return sum((-x) ** i / factorial(i) for i in range(n + 1))

    def lower(x):
        return F(estimate(x, 19) * D // 1, D)

    def upper(x):
        return F(1 + estimate(x, 20) * D // 1, D)

    p = lower((3 - F(root, D)) / 32)
    P = upper((3 - F(root + 1, D)) / 32)
    low = lower(F(3, 16))
    factor = lower(F(2, 16))
    d = F(65, 6000) * P**2
    incoming = F(3, 600) * P**2
    a = lower(F(1)) / 48
    b = p * p * low**3 * factor / 48
    c = F(65, 6000) * p**2 * factor
    race = [
        a / (a + P**5 / 48 + d + incoming),
        b / (b + d + incoming),
        c / (c + d + incoming),
    ]
    first = race[0] * race[1]
    second = first * race[2]
    assert first > F(73983, 1000000) and second > F(27853, 1000000)
    probs = [F(k * D // 1, D) for k in (first, second)]
    return dict(
        race_floors=[str(F(k * D // 1, D)) for k in race],
        score_floors=list(map(str, probs)),
        no_success_192_upper=[str(F(1 + ((1 - k) ** 192) * D // 1, D)) for k in probs],
    )


def recount(trial):
    tapes = [{} for _ in range(20)]
    for row in reversed(trial):
        (
            stage,
            kind,
            index,
            choice,
            homes,
            versions,
            ticks,
            mask,
            before,
            after,
            extra,
            outcome,
        ) = row
        ready = mask + 1 == 1 << len(homes)
        assert ready == (outcome != "waiting")
        if not ready:
            assert before == after and not extra
        for k, h in enumerate(homes):
            assert versions[k] not in tapes[h]
            tapes[h][versions[k]] = (ticks[k], mask >> k & 1, before[k], after[k], row)
    for h, tape in enumerate(tapes):
        t = 0
        price = 9 if h == 8 else 7 if h in (2, 1, 3, 4, 7) else 6
        for version in range(1, len(tape) + 1):
            stamp, bit, entry, exit, row = tape[version]
            t += bit
            assert stamp == t and entry == price and exit >= 6
            price = exit

    def tape(h, stage):
        return [
            packet[-1]
            for k, packet in sorted(tapes[h].items())
            if packet[-1][0] == stage
        ]

    # Recover directions from the initial paid odd comparisons.
    src = [row for row in tape(2, "prepare") if row[-1] == "odd"]
    assert len(src) <= 1
    s = 2 * src[0][3] - 1 if src else 0
    (arrival,) = [row for row in tape(7, "carry") if row[-1] == "odd"]
    t = 1 - 2 * arrival[3]
    assert arrival[4] == [4, 7] and arrival[9] == [6, 6]
    quota = Counter(trials=1)
    face = None
    incoming = False
    rows = tape(7, "free")
    for j, r in enumerate(rows):
        (
            _,
            kind,
            index,
            choice,
            homes,
            versions,
            ticks,
            mask,
            before,
            after,
            extra,
            result,
        ) = r
        k = homes.index(7)
        if result == "transferred" and after[k] > before[k]:
            incoming = True
        if result == "waiting":
            continue
        if kind == "face" and index == 10 and face is None:
            face = result
            quota[face] += 1
            earlier = [
                v
                for v in tape(4, "free")
                if v[1:3] == ["face", 0]
                and v[-1] == "released"
                and v[5][v[4].index(4)] < versions[homes.index(4)]
            ]
            assert (face == "stable") == bool(earlier)
            if face == "stable":
                assert s * t == -1
                quota["stable_no_incoming"] += int(not incoming)
                quota["stable_at_tick_sum"] += ticks[k] - arrival[6][1]
        if extra:
            assert result == "odd" and len(extra) == 2 and j == len(rows) - 1
            quota["departure"] += 1
        elif (
            face is not None
            and homes == [7, 17]
            and kind == "load"
            and choice == int(t < 0)
        ):
            assert (
                result == "insufficient_reserve"
                and j == len(rows) - 1
                and face == "stable"
            )
            assert before == after and min(before) == 6
            quota["refusal"] += 1
            quota["refusal_no_incoming"] += int(not incoming)
            quota["refusal_at_tick_sum"] += ticks[k] - arrival[6][1]
    assert quota["refusal"] + quota["departure"] == 1
    quota["departed_before_face"] += int(face is None)
    return s, t, quota


def collect():
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    raw = gzip.decompress(DATA.read_bytes())
    assert sha256(raw).hexdigest() == PIN
    counts, pooled = {}, {}
    for trial in json.loads(raw):
        s, t, q = recount(trial)
        counts.setdefault(f"{s},{t}", Counter()).update(q)
        pooled.setdefault(str(s * t), Counter()).update(q)
    assert len(counts) == 6 and all(v["trials"] == 96 for v in counts.values())
    for k, q in pooled.items():
        assert q["released"] + q["stable"] + q["departed_before_face"] == 192
        if k != "-1":
            assert q["stable"] == q["refusal"] == 0
    return dict(
        raw=PIN, geometry=geometry(), bounds=bounds(), pooled=pooled, counts=counts
    )


if __name__ == "__main__":
    out = collect()
    target = Path(__file__).with_suffix(".json")
    if target.exists():
        assert json.loads(target.read_text()) == out
    else:
        target.write_text(json.dumps(out, indent=2) + "\n")
    print(out["bounds"], out["pooled"], out["counts"])
