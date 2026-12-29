"""Verify the clock probe from local funding, bilateral tickets and credited prefixes."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "exchange.py"))
reader, study, contacts = (lab[name] for name in ("reader", "study", "contacts"))


def check_visits(record, roster, readers, edges, empty, plan, *, funding_record=True):
    """Rebuild each admission at a local prefix or after full clearance."""
    assert len(record) == (4 if funding_record else 3)
    raw, left, right = record[:3]
    logs, credits = reader["trace"](raw, roster, readers)
    assert credits == [left, right]
    stock = Counter({u: int(u not in empty) for u in edges})
    hand = {u: contacts(u).index(v) for u, v in edges.items()}
    funding = defaultdict(dict)
    seen = defaultdict(bytearray)
    lane = 0

    def append(u, word):
        assert logs[u][len(seen[u])] == word
        seen[u].append(word)

    def serve(batch, stop=None):
        nonlocal lane
        for u, n in Counter(batch).items():
            funding[u].setdefault(len(seen.get(u, ())), []).append(n)
            stock[u] += n
        idle = 0
        while idle < 2:
            incoming = defaultdict(list)
            for u, count in stock.items():
                if count <= 1 or u % 2 != lane:
                    continue
                for _ in range(min(count - 1, 3)):
                    code = hand.get(u, 0)
                    payee = contacts(u)[code]
                    append(u, code)
                    hand[u] = (code + 1) % 3
                    stock[u] -= 1
                    incoming[payee].append(u)
            for v, senders in incoming.items():
                if not study["working"](v):
                    continue
                payers = roster[str(v)][1]
                for u in sorted(senders, key=payers.index):
                    append(v, 3 + payers.index(u))
                    stock[v] += 1
            lane ^= 1
            idle = 0 if incoming else idle + 1
            if stop and len(seen.get(stop[0], ())) == stop[1]:
                return
        assert stop is None and max(stock.values()) <= 1

    for batch, stop in plan:
        serve(batch, stop)
    assert logs == dict(seen)
    # A grant at the end of a word appears only with a subsequent entry.
    visible = {str(u): [[j, values] for j, values in panels.items()
                        if j < len(logs.get(u, ()))] for u, panels in funding.items()}
    # The all-pairs survey retains payments and both credit series only.
    if funding_record:
        assert record[3] == {u: series for u, series in visible.items() if series}
    return logs


def replay(record, roster, names, edges, empty, trials, arm, probe):
    x, b, d, t = (names[i] for i in (32674364, 32674360, 32676953, 32676958))
    plan = []
    if arm in ("direct", "via"):
        prep, launch = trials[int(arm == "via")]
        plan.append((prep, None))
    else:
        edges = {i: edges[i] for i in names.values()}
        empty = (b,)
        if arm == "before":
            plan.append(([b], None))
        plan.append(([x], (b, 1)))
        if arm == "late":
            plan.append(([x], (x, 4)))
            launch = [b]
        else:
            launch = [x, b] if arm == "at" else [x]
    plan.append((launch, (d, 4) if probe == "local" else None))
    if probe in ("after", "local"):
        plan.append(([d, d], None))
    elif probe.isdigit():
        plan.append(([int(probe)], None))
    return check_visits(record, roster, (t, d), edges, empty, plan)


def deposit(logs, roster, names):
    """Use only the first issues into D and the two senders' local predecessors."""
    d, p, q, v, k = (names[i] for i in (32676953, 32676930, 32676940, 32674355, 32674341))
    assert min(logs[d][:2]) >= 3 and {roster[str(d)][1][c - 3] for c in logs[d][:2]} == {p, q}
    # Each sender supplies the prefix ending in its issue to the next reader.
    meter = study["Q"]
    local = Counter()
    for u, target in ((p, d), (q, d), (k, p), (v, q)):
        words = logs[u]
        end = words.index(contacts(u).index(target))
        assert end == (1 if u in (p, q) else 3)
        for word in words[:end + 1]:
            local[u] += meter.get(u, 0) if word >= 3 else -meter.get(contacts(u)[word], 0)
    local[d] = 2 * meter.get(d, 0)
    assert study["sparse"](local) == {p: 2, q: 2, v: 1}
    # Audit the sufficiency of those five prefixes against the full causal history.
    paid = study["past"](logs, roster, d, 2)
    all_local = Counter()
    for (i, j), n in paid.items():
        all_local[i] -= n * meter.get(j, 0)
        all_local[j] += n * meter.get(j, 0)
    near = study["ball"](d, 2)
    assert study["sparse"](local) == study["sparse"]({i: all_local[i] for i in near})
    return sum(paid.values())


def verify():
    data = study["book"](HERE / "echo.json.gz")
    original = study["book"](HERE / "exchange.json.gz")
    assert len(data["rosters"]) == 2
    checks = Counter()
    for pr, roster in enumerate(data["rosters"]):
        for u, (doors, payers) in roster.items():
            assert tuple(doors) == contacts(int(u))
            assert payers == sorted(filter(study["working"], doors), reverse=bool(pr))
        for key, names, edges, empty, trials in lab["mounts"]():
            label = f"{key}/{pr}"
            arms = data["data"].pop(label)
            d, t, b, r = (names[i] for i in (32676953, 32676958, 32674360, 32676943))
            near = study["ball"](d, 2)
            pairs = list(product(*[sorted(i for i in near if i % 2 == lane) for lane in (0, 1)]))
            assert len(pairs) == 21
            assert set(arms) == {"direct", "via", "before", "at", "late"}
            for arm, programs in arms.items():
                probes = {"none", "local", "after"}
                if arm in ("direct", "via"):
                    probes.update(map(str, near))
                    baseline = original["data"][label][int(arm == "via")][1]
                    assert programs["none"][0] == baseline[0]
                if arm == "late":
                    probes = {"miss"}
                assert set(programs) == probes
                for mode, record in programs.items():
                    logs = replay(record, roster, names, edges, empty, trials, arm, mode)
                    if mode == "miss":
                        assert logs[d][0] >= 3 and logs[d][1] < 3
                        checks["miss"] += 1
                        continue
                    assert deposit(logs, roster, names) == (12 if arm == "via" else 14)
                    if mode in ("local", "after"):
                        expect = 2 if arm == "via" else 1
                        assert record[2] == [0, 0, 1, expect, 2] and record[1] == [2, 3, 4]
                        assert record[0][str(d)] == arms["direct"][mode][0][str(d)]
                        assert (logs[r][3] >= 3) == (expect == 2)
                        assert sum(study["past"](logs, roster, d, 4).values()) == (
                            60 if expect == 2 else 41)
                        checks[mode, expect] += 1
            for u in near:
                a, b1 = [arms[arm][str(u)] for arm in ("direct", "via")]
                for i in near:
                    assert a[0].get(str(i)) == b1[0].get(str(i))
                    assert a[3].get(str(i)) == b1[3].get(str(i))
                for pair in pairs:
                    assert reader["trace"](a[0], roster, pair)[1] == reader["trace"](b1[0], roster, pair)[1]
                    checks["one"] += 1
            for mode in ("none", "local", "after"):
                before, at = [arms[arm][mode] for arm in ("before", "at")]
                assert before[:3] == at[:3]
                assert before[3][str(b)] == [[0, [1]]] and at[3][str(b)] == [[1, [1]]]
                assert {**before[3], str(b): at[3][str(b)]} == at[3]
                checks["same"] += 1
    assert not data["data"]
    return dict(checks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
