"""Test the frozen first-payer cycle. See PAYER_TRANSFER.md."""

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_twelve.py"))
Y, B = A["Y"], A["B"]
PLAN = "64cb5fce8e014a1e03820ad57b726fab4d9aae79d1851c624c4aa3eba1f25c33"


def table():
    raw = (HERE / "PAYER_TRANSFER_PLAN.md").read_bytes()
    assert sha256(raw).hexdigest() == PLAN
    labels = [s.split(chr(96))[1] for s in raw.decode().splitlines() if chr(96) in s]
    assert len(labels) == 3 and all(len(s) == 43 for s in labels)
    return labels


def walk(links, start, h, e=0):
    p = []
    turns = {}
    u = h
    while u in links:
        p.append(u)
        pos = turns.get(u, start[u])
        extra = e if u == B and u not in turns else 0
        turns[u] = (pos + 1 + extra) % 3
        u = links[u][pos]
        assert len(p) < 5000
    return p, turns


def observations(links, start, h):
    # All three settings agree up to the second arrival at 6369. Its
    # next door with 0 or 1 extra is collection, so we can use that prefix.
    p, _ = walk(links, start, h, 2)
    assert h not in (B, Y)
    seen = 0
    obs = []
    for i, u in enumerate(p):
        if u == B:
            seen += 1
        if u != Y:
            continue
        k = len(obs)
        assert seen == (k + 1) // 3 and k < 8
        if not k:
            first = i
            payer = p[i - 1]
            assert payer in (5873, 5877)
        t, r = divmod(i - first, 2)
        assert not r
        obs.append((payer, t, k))
    return p, tuple(obs)


def compile_forecast(obs, labels):
    score = Counter()
    cells = {}
    for payer, t, k in obs:
        slot = (t + (31 if payer == 5877 else 0)) % 43
        for q in range(3):
            if q == 1 and k >= 5:
                continue
            true = k % 3 if q == 0 else int(k < 2 or (q == 2 and k in (3, 4)))
            prediction = labels[q][slot]
            outcome = (
                "unknown"
                if prediction == "."
                else "right"
                if int(prediction) == true
                else "wrong"
            )
            score[q, outcome] += 1
            cells[payer, t, q] = true
    return score, cells


def original(labels):
    m = A["M"]
    results, _, paths = m["records"]()
    table = [["."] * 43 for _ in range(4)]
    for h, p in paths.items():
        times = m["visits"](p)
        offset = 31 * (p[times[0] - 1] == 5877)
        for k, pos in enumerate(times):
            gap, r = divmod(pos - times[0], 2)
            assert not r
            slot = (gap + offset) % 43
            for i in (-1, 0, 1, 2):
                if i >= 0 and (h, k, i) not in results:
                    continue
                value = str(k % 3 if i < 0 else int(results[h, k, i]))
                row = table[i + 1]
                assert row[slot] in (".", value)
                row[slot] = value
    assert ["".join(t) for t in table] == [labels[0], labels[1], labels[1], labels[2]]


def survey():
    labels = table()
    original(labels)
    sink, links, hand, book, paths, jobs = A["data"]()
    assert links[Y] == [5873, B, 5877] and links[B] == [sink, sink, Y]
    start = {u: (hand[u] + sum(r[:3])) % 3 for u, r in book.items()}
    assert (start[Y], start[B]) == (0, 2)
    origins = sorted(set(jobs) - {Y})
    assert len(origins) == 48
    before = {h: observations(links, start, h) for h in origins}
    support = {h: set(p) for h, (p, _) in before.items()}
    old = tuple(obs for _, obs in before.values())
    for h, (p, obs) in before.items():
        assert p[: len(paths[h])] == paths[h]
        score, _ = compile_forecast(obs, labels)
        assert all(t == "right" for _, t in score)
    panels = Counter()
    touched = Counter()
    for u in sorted(links):
        _, d = walk(links, start, u)
        if Y in d or B in d:
            continue
        diff = {w for w, v in d.items() if start[w] != v}
        alt = None
        key = []
        for h in origins:
            p, obs = before[h]
            if not diff.isdisjoint(support[h]):
                if alt is None:
                    alt = start | d
                new, records = observations(links, alt, h)
                touched["new path"] += new != p
                touched["new stops"] += records != obs
                obs = records
            key.append(obs)
        panels[tuple(key)] += 1
    print(
        "Clearances, panels, changed routes and records",
        panels.total(),
        len(panels),
        touched,
    )
    totals = Counter()
    changed = Counter()
    collisions = Counter()
    visits = Counter()
    for key, n in panels.items():
        reading = defaultdict(set)
        for previous, row in zip(old, key, strict=True):
            visits[len(row)] += n
            scores, results = compile_forecast(row, labels)
            for cell, i in scores.items():
                totals[cell] += n * i
                if row != previous:
                    changed[cell] += n * i
            for cell, v in results.items():
                reading[cell].add(v)
        conflicts = {(a, t, q) for (a, t, q), vs in reading.items() if len(vs) > 1}
        for q in range(3):
            lag = [t for a, t, k in conflicts if k == q]
            if lag:
                collisions[q, min(lag)] += n
    print("Visits", visits)
    print("All scores", totals)
    print("Changed only", changed)
    print(
        "Collisions",
        [
            (
                q,
                sum(n for (k, t), n in collisions.items() if k == q),
                min(t for k, t in collisions if k == q),
            )
            for q in range(3)
        ],
    )
    assert (panels.total(), len(panels)) == (6373, 60)
    assert touched == {"new path": 26386, "new stops": 4860}
    assert visits == {1: 222486, 3: 31814, 4: 32409, 6: 12796, 7: 6398, 8: 1}
    assert visits.total() == 6373 * 48
    for q, (yes, no, skip, modified, n, first) in enumerate(
        [
            (558140, 6557, 4437, 12371, 487, 6),
            (534209, 3391, 5939, 11783, 483, 12),
            (560101, 4596, 4437, 14332, 486, 6),
        ]
    ):
        assert [totals[q, i] for i in ("right", "wrong", "unknown")] == [yes, no, skip]
        assert [changed[q, i] for i in ("right", "wrong", "unknown")] == [
            modified,
            no,
            skip,
        ]
        lags = {t: i for (k, t), i in collisions.items() if k == q}
        assert (sum(lags.values()), min(lags)) == (n, first)
    return panels, totals, changed, collisions, visits, touched


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    survey()
