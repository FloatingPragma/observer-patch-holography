"""Check the contact price, excitation prefix and prompt local range from receipts."""

from bisect import bisect_left, bisect_right
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ECHO = run_path(str(HERE.parents[1] / "read.py"))
load = ECHO["load"]
ledger = ECHO["FLIGHT"]["ledger"]
DOORS = bytes(i % 8 for i in range(256))


def receipts(ledger_table, to, sender):
    _, _, partners, issues = ledger_table
    return [partners[a] for a in issues[sender] if partners[a][0] == to]


def catalog(old, roster, sample):
    _, _, y, f, o = sample["members"]
    table = ledger(old, roster)
    _, _, partners, issues = table
    frames = receipts(table, o, sample["clocks"][str(o)]), receipts(table, y, f)
    direct = (
        [a for a in issues[o] if partners[a][0] == y],
        [a for a in issues[y] if partners[a][0] == o],
    )
    return table, frames, direct


def passive(base):
    totals = Counter()
    examples = set()
    for guide, arms in base["trials"].items():
        for name in arms["0"]["runs"]:
            panels = []
            for sample in arms.values():
                _, _, y, _, _ = sample["members"]
                old = sample["runs"][name]
                (_, pages, partners, _), (K, F), (queries, replies) = catalog(
                    old, base["roster"], sample
                )
                choices = {}
                for j, opening in enumerate(K[:-1], 1):
                    i = bisect_right(queries, opening)
                    if i == len(queries):
                        continue
                    a = queries[i]
                    b = partners[a]
                    i = bisect_right(replies, b)
                    if i == len(replies):
                        continue
                    c = replies[i]
                    d = partners[c]
                    choices[j] = (
                        bytes(pages[y][b[1] - 1 : c[1]]).translate(DOORS),
                        (
                            bisect_left(K, a),
                            bisect_left(F, b),
                            bisect_left(F, c),
                            bisect_left(K, d),
                        ),
                        (a, b, c, d),
                    )
                panels.append(choices)
            vacant, occupied = panels
            for gate in vacant.keys() & occupied.keys():
                totals[guide, "eligible"] += 1
                x, left, ev1 = vacant[gate]
                y_seq, right, ev2 = occupied[gate]
                if x != y_seq:
                    continue
                totals[guide, "matched"] += 1
                examples.add((guide, name, ev1, ev2))
                assert left[3] - left[0] == right[3] - right[0]
                assert left[2] - left[1] == right[2] - right[1]
                if (guide, name, gate) == ("ring", "222/long", 32):
                    assert (left, right) == ((32, 33, 33, 32), (33, 33, 33, 33))
    assert [totals[g, "matched"] for g in ("bypass", "ring")] == [94, 20]
    print(
        "Opportunities with matched Y words / eligible matched gates:",
        {g: (totals[g, "matched"], totals[g, "eligible"]) for g in ("bypass", "ring")},
        "; distinct pairs within the named experimental arms:",
        len(examples),
    )


def ticket(row, home, roster):
    h, dest, issue, receive, i, j = row
    assert h == str(home) and i > 0 and j > 0
    assert roster[h]["doors"][issue % 8] == int(dest)
    assert roster[dest]["incoming"][receive % 8 - 3] == home and 3 <= receive % 8 < 6
    assert issue // 8 == receive // 8
    return issue % 8


def price_before(meter, old, mirror_key, words, cut, c, occupied, roster):
    starter = bytes.fromhex(old["prior"][mirror_key])
    quotes = meter["opening"]
    opening_cost = len(quotes) - 1
    assert 0 < opening_cost <= 4 and len(quotes[-1]) == 3
    turn = [ticket(t, int(mirror_key), roster) for t in quotes[-1]]
    for m, bought in enumerate(quotes):
        assert bought == quotes[-1][: max(0, 3 + m - opening_cost)]
    assert all(n == (turn[0] + j) % 3 for j, n in enumerate(turn))
    suffix = words[len(starter) : cut]
    principal = 4 - opening_cost
    deposits = sum(sum(ns) for v, ns in meter["funding"] if len(starter) <= v <= cut)
    assert deposits == sum(sum(ns) for _, ns in meter["funding"])
    assert all(len(starter) <= v <= cut for v in meter["collected"])
    stock = (
        principal
        + sum(1 if w % 8 >= 3 else -1 for w in suffix)
        + deposits
        - len(meter["collected"])
    )
    assert stock >= 0
    issues = [w % 8 for w in suffix if w % 8 < 3]
    assert all(w == turn[i % 3] for i, w in enumerate(issues))
    first = turn[len(issues) % 3]
    assert all(not b for b in meter["source"][:-1])
    assert len(meter["source"][-1]) == 1
    ticket(meter["source"][-1][0], c, roster)
    assert len(meter["source"]) - 1 == 2 - int(occupied)
    return stock, first


def measure(base, gate, width, meters):
    records = load(HERE / f"gate-{gate}-{width}.json.gz")
    roster = base["roster"]
    results = {}
    nforecasts = 0
    for key, trial in records.items():
        guide, occ, pattern, kind = key.split("/")
        sample = base["trials"][guide][occ]
        c, p, y, f, o = sample["members"]
        emitter_key, mirror_key = str(o), str(y)
        old = sample["runs"][f"{pattern}/{kind}"]
        table, (K, F), _ = catalog(old, roster, sample)
        normal = trial["ordinary"]
        assert normal.keys() == old["words"].keys()
        pages = {}
        for h, ws in normal.items():
            assert bytes.fromhex(ws).translate(DOORS) == bytes.fromhex(
                old["words"][h]
            ).translate(DOORS)
            pages[h] = bytes.fromhex(old["prior"][h] + ws)
        events, dates = ECHO["shot"](
            table, normal, old, (y, f, o), (K, F), gate, "both"
        )
        a, b, response, _ = events
        if (gate, guide, pattern, kind) == (32, "ring", "222", "long"):
            assert pages[mirror_key][b[1] - 1 : response[1]] == bytes.fromhex(
                "fd f9 fa f8"
            )
        assert b == (y, trial["request"])
        assert pages[mirror_key][b[1] - 1] == 248 + 3 + roster[mirror_key][
            "incoming"
        ].index(o)
        cut = trial["cut"]
        first_reply = {}
        first_date = None
        if meters is not None:
            stock, start = price_before(
                meters[key],
                old,
                mirror_key,
                pages[mirror_key],
                cut[mirror_key],
                c,
                occ,
                roster,
            )
            forecast = [
                [(start + j) % 3 for j in range(min(3, max(0, stock + n - 1)))]
                for n in range(4)
            ]
        for n, report in enumerate(trial["reports"]):
            recorder = {h: bytes.fromhex(ws) for h, ws in report.items()}
            if n == 0:
                assert all(
                    ws == pages[h][cut[h] : cut[h] + len(ws)]
                    for h, ws in recorder.items()
                )
            issues = list(recorder[mirror_key])
            assert all(w // 8 == 31 and w % 8 < 3 for w in issues)
            actual = [w % 8 for w in issues]
            assert len(actual) == len(set(actual))
            if meters is not None:
                assert actual == forecast[n]
                nforecasts += 1
            for peer in (o, f, p):
                h = str(peer)
                lane = roster[mirror_key]["doors"].index(peer)
                incoming = 3 + roster[h]["incoming"].index(y)
                mirror_in = [j for j, w in enumerate(recorder[h]) if w % 8 == incoming]
                assert len(mirror_in) == int(lane in actual)
                if not mirror_in:
                    continue
                j = mirror_in[0]
                assert recorder[h][j] == 248 + incoming
                first_reply.setdefault(peer, n)
                if peer == o:
                    interval = (
                        pages[emitter_key][a[1] : cut[emitter_key]]
                        + recorder[emitter_key][:j]
                    )
                    assert all(w % 8 < 3 for w in interval)
                    first_date = (dates[0], len(interval))
        assert first_reply.keys() == {o, f, p}
        if meters is not None:
            for lane, peer in enumerate(roster[mirror_key]["doors"]):
                kth = (lane - start) % 3 + 1
                assert first_reply[peer] == max(0, 1 + kth - stock)
        results[key] = (first_reply[o], first_date, dates[-1])
    print(
        f"K{gate} collar {width}: {len(records)} prompt returns, {nforecasts} prior forecasts.",
        "Ring 222/long: (price, (launch K, intervening O issues), ordinary return K)",
        [results[f"ring/{i}/222/long"] for i in (0, 1)],
    )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    banks = load(HERE.parents[2] / "books.json.gz")
    assert banks["14"] == banks["18"]
    base = banks["14"]
    passive(base)
    for gate in (21, 32, 39, 73):
        price = (
            load(HERE / f"meter-{gate}-14.json.gz") if gate in (21, 39, 73) else None
        )
        result = measure(base, gate, 14, price)
        if gate == 39:
            assert load(HERE / "gate-39-14.json.gz") == load(
                HERE / "gate-39-18.json.gz"
            )
            assert measure(banks["18"], gate, 18, None) == result
            assert [result[f"ring/{i}/222/long"] for i in (0, 1)] == [
                (1, (40, 1), 42),
                (3, (39, 1), 129),
            ]
        if gate == 73:
            histogram = {
                f"{g}/{o}": dict(
                    Counter(
                        v[0] for k, v in result.items() if k.startswith(f"{g}/{o}/")
                    )
                )
                for g in ("ring", "bypass")
                for o in ("0", "1")
            }
            print(
                "Held K73 prompt direct prices (grant amount: preparations)", histogram
            )
            assert histogram == {
                "ring/0": {1: 2, 3: 6},
                "ring/1": {2: 6, 3: 2},
                "bypass/0": {1: 2, 3: 6},
                "bypass/1": {1: 2, 3: 6},
            }
