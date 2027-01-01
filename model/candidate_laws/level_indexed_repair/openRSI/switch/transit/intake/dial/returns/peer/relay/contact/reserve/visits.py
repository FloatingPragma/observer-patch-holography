"""Predict the reserve threshold at a named close from matched ordinary records."""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "passive.py"))
R, C, Z = P["R"], P["C"], P["Z"]


def visits(words, sink):
    # Station 0 has funded surplus on every purchase. It receives first,
    # so the first paying lane is odd. Dates are service labels only.
    assert words[0][0][0]
    mail = defaultdict(deque)
    todo = deque(words)
    tags = {u: [] for u in words}
    burst = Counter()
    while todo:
        u = todo.popleft()
        dates = tags[u]
        row = words[u]
        while len(dates) < len(row):
            inc, v = row[len(dates)]
            if inc:
                if not mail[v, u]:
                    break
                tag = mail[v, u].popleft() + 1
                if dates:
                    assert tag >= dates[-1] + (2 if burst[u] else 0)
                burst[u] = 0
            else:
                tag = dates[-1] if dates else 1 - u % 2
                if burst[u] and burst[u] % 3 == 0:
                    tag += 2
                burst[u] += 1
                if v != sink:
                    if not mail[u, v]:
                        todo.append(v)
                    mail[u, v].append(tag)
            assert (tag + u) % 2 == 1
            dates.append(tag)
    assert not any(mail.values())
    assert all(len(tags[u]) == len(w) for u, w in words.items())
    return tags


def check(name, obs, expected):
    totals = Counter()
    for label, words, r, _ in obs:
        tags = visits(words, r["sink"])
        height = Z["T"]["CHAIN"]["count"](words, r["sink"], True)[0]
        for u, stops in P["STOPS"].items():
            w = words[u]
            at = [i for i, (inc, v) in enumerate(w) if inc]
            for credit in stops:
                n = credit - r["start"][str(u)][0]
                if n >= len(at) or at[n] == at[n - 1] + 1:
                    continue
                lo = at[n - 1]
                hi = at[n]
                while hi + 1 < len(w) and w[hi + 1][0]:
                    hi += 1
                q = at[n] - lo - 1
                payers = {v for inc, v in w[at[n] : hi + 1]}
                m = len(payers)
                assert 1 <= q <= 3 and m == hi - at[n] + 1
                t = tags[u][lo]
                change = tags[u][hi] - t
                assert change in (2, 4)
                assert change == height[u][hi][1] - height[u][lo][1]
                if change == 4:
                    assert m > 3 - q
                early = 0
                if change == 4 and q == 1:
                    # The two extra doors address the other two payers.
                    doors = set(r["roster"][str(u)][0])
                    assert doors == payers and len(doors) == 3
                    for v in doors - {w[lo + 1][1]}:
                        previous = [x for x, d in zip(words[v], tags[v]) if d <= t + 1]
                        assert previous
                        offers = sum(
                            not inc and d == t + 1
                            for (inc, _), d in zip(words[v], tags[v])
                        )
                        upcoming = next(
                            p
                            for (inc, p), d in zip(words[v], tags[v])
                            if not inc and d > t + 1
                        )
                        early += int(offers < 3 and upcoming == u)
                    assert early == 2
                assert (u, credit) not in expected[name, label]
                expected[name, label][u, credit] = (change, q, m, payers)
                totals[change, q, early] += 1
    return totals


def compare(expected):
    archive = R["R"]["T"]["F"]["archive"]
    existing = archive(
        HERE,
        "stops",
        "da375df86cac54155cbfd77e12b19b49a7b4785bd6557e5411a9870bc2420402",
    )
    new = archive(
        HERE,
        "interventions",
        "28c7a53d6989350449edc2682d1243e0dae2792ca889a871fe37bfd4bb05e1c9",
    )
    follow = archive(
        HERE,
        "follow",
        "370840c0e558ab203ba90ac25ff10dce1826b69e87d4d7fd6742f64d97ca84c1",
    )
    data = {("F", k): v for k, v in existing.items()}
    data.update({("N", k): v for k, v in new.items()})
    data.update({tuple(k.split("/")): v for k, v in follow.items()})
    assert data.keys() == expected.keys() and len(data) == 579
    totals = Counter()
    direct = Counter()
    for key, cuts in expected.items():
        name, label = key
        assert len(cuts) == len(data[key])
        for (u, credit), (gap, q, m, payers) in cuts.items():
            row = data[key][f"{u}/{credit}"]
            assert len(row) == 4
            priority = {69: (44, 96, 98), 96: (69, 71, 131)}[u]
            amounts = []
            for code in row:
                ops = [x % 8 for x in bytes.fromhex(code)]
                assert all(x < 6 for x in ops) and ops[-1] >= 3
                last = max(i for i, x in enumerate(ops) if x < 3)
                assert payers <= {priority[x - 3] for x in ops if x >= 3}
                assert not payers <= {priority[x - 3] for x in ops[:last] if x >= 3}
                amounts.append(sum(x < 3 for x in ops))
            one, two, three, four = amounts
            if gap == 2:
                assert two == three == four == 3
            else:
                assert (two, three) in ((4, 5), (5, 6)) and four == 6
                if q != 2:
                    assert two == 5
            totals[gap, two] += 1
            if name in ("S", "D", "P"):
                direct[gap, two] += 1
    print("All panels", totals, "follow-up", direct)
    assert sum(direct.values()) == 1646 and direct[2, 3] == 779
    assert totals[2, 3] == 1386 and sum(totals.values()) == 2685


def main():
    expected = defaultdict(dict)
    counts = Counter()
    for name, obs in (
        ("N", P["new"]()),
        ("F", R["read"]()),
        ("S", R["R"]["books"](False)),
        ("D", R["R"]["books"](True)),
        ("P", C["extra"]()),
    ):
        result = check(name, obs, expected)
        print(name, result, flush=True)
        counts.update(result)
    assert sum(counts.values()) == 2685
    assert counts[4, 1, 2] == 93
    compare(expected)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
