"""Read the junction word, verify the arm records and audit the bench independently."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "arms.py"))
R = run_path(str(HERE / "read.py"))
N, K, B, Z, X, Y = (A[k] for k in "NKBZXY")
OLD = HERE.parents[1] / "energy/rest_pair/outlet_calibration/reciprocal_bonds/extended_pickup/clock/free_return"


def decode(chart, u, raw):
    return [(-chart[u][0][op] if op < 3 else chart[u][1][op-3])
            for op in bytes.fromhex(raw)]


def compare(word, a=N, b=X):
    """The first two replies at one junction suffice. Return sign of A minus B."""
    assert word[:2] == [-a, -b]
    if word[3] > 0:
        assert set(word[2:4]) == {a, b}
        return 0
    assert {word[2], word[4]} == {a, b}
    return -1 if word[2] == a else 1


def check_arm(chart, words, tree):
    children = defaultdict(list)
    for u, v in tree:
        children[v].append(u)
    for u, v in tree:
        expected = [v]
        for child in children[u]:
            expected.extend((-child, child))
        expected.append(-v)
        assert decode(chart, u, words[str(u)])[:len(expected)] == expected


def ledger(chart, row, bench, prior, root, extra, park=False):
    """Reconstruct funds, orientations, signed preparation cuts and final balances."""
    state = {int(u): list(pair) for u, pair in prior["residents"].items()}
    assert state.pop(Y)[0] == 1
    sink = prior["sink"] + 1
    cuts = Counter(prior["cuts"])
    for stage in (bench, row):
        pages = defaultdict(bytearray)
        for job, info in stage["jobs"]:
            if job == "fill":
                assert info not in state
                state[info] = [1, None]
                continue
            u, v, out, inc, _, _ = info
            assert chart[u][0][out] == v and 3 <= inc < 6 and chart[v][1][inc-3] == u
            assert state[u][1] in (None, out)
            state[u][1] = (out+1) % 3
            pages[str(u)].append(out)
            pages[str(v)].append(inc)
            if job == "turn":
                sink += 1
            else:
                assert job == "sale" and (u, v) == (N, Z) and state[u][0] == 2
                state[u][0] -= 1
                state[v][0] += 1
        assert {k: v.hex() for k, v in pages.items()} == stage["pages"]
        cuts.update({k: len(v) for k, v in pages.items()})
        if stage is bench and park:
            state[Z][0] -= 1
            sink += 1
    state[root][0] += extra
    assert cuts == row["cuts"] and sink == row["sink"] == row["end_sink"]
    assert set(state) == set(map(int, row["residents"]))
    balance = Counter()
    for u, (n, h) in state.items():
        amount, door = row["residents"][str(u)]
        assert n == amount and h in (None, door)
        balance[str(u)] = amount
    R["local_clocks"](chart, row["books"])
    for k, raw in row["books"].items():
        hand = row["residents"].get(k, [0, None])[1]
        for op in bytes.fromhex(raw):
            if op < 3:
                # Initially vacant stations expose their first door on first issue.
                assert hand in (None, op) and balance[k] >= 2
                hand = (op+1) % 3
                balance[k] -= 1
            else:
                balance[k] += 1
    assert dict(balance) == row["end"] and max(balance.values()) == 1


def calibrate(chart, cases, stars, bench, old):
    links = defaultdict(set)
    for (u, v, w), row in zip(stars, cases, strict=True):
        ledger(chart, row, bench, old, u, 2, park=True)
        words = row["books"]
        seen = decode(chart, u, words[str(u)])
        assert compare(seen, v, w) == 0
        assert seen[2:4] == [x for x in chart[u][1] if x in (v, w)]
        check_arm(chart, words, ((v, u), (w, u)))
        x, y = frozenset((u, v)), frozenset((u, w))
        links[x].add(y)
        links[y].add(x)
    reached = {next(iter(links))}
    while not reached == set(links):
        new = reached.union(*(links[e] for e in reached))
        assert reached < new
        reached = new
    return reached


def bracket(chart, row, t, ref):
    words = row["books"]
    result = compare(decode(chart, Z, words[str(Z)]))
    assert result == (len(t) > len(ref)) - (len(t) < len(ref))
    assert not dict(t).keys() & dict(ref).keys()
    check_arm(chart, words, t)
    check_arm(chart, words, ref)
    assert decode(chart, N, words[str(N)]) == [Z, -K, K, -B, B, -Z, Z, -K]
    return result


def read(chart, cases, blind, old):
    doors = {u: pair[0] for u, pair in chart.items()}
    panel, ladder = A["menu"](doors)
    bench = cases["bench"]
    stars = list(A["stars"](doors, panel, ladder))
    links = calibrate(chart, cases["stars"], stars, bench["flight"], old["flight"])
    assert len(links) == 30 and len(stars) == 42
    count, samples = Counter(), defaultdict(set)
    assert len(cases["races"]) == 435 and len(cases["controls"]) == len(panel)
    for i, (t, transcript) in enumerate(zip(panel, blind, strict=True)):
        size = len(t)
        for delta in (-1, 0, 1):
            row = cases["races"][f"{i}/{delta}"]
            ledger(chart, row, bench["flight"], old["flight"], Z, 1)
            ref = ladder[size+delta]
            assert all(frozenset(e) in links for e in t+ref)
            bracket(chart, row, t, ref)
            if not delta:
                match = row
                samples[row["pages"].get(str(N), "")].add(size)
        for name, row in cases["controls"][str(i)].items():
            arm = {"single": "flight", "quiet": "blank"}.get(name, name)
            ledger(chart, row, bench[arm], old[arm], Z, int(name in ("local", "blank")))
            if name == "quiet":
                assert not row["books"]
            elif name == "local":
                assert row["books"] == match["books"]
            else:
                check_arm(chart, row["books"], t)
                check_arm(chart, row["books"], ladder[size])
                assert decode(chart, Z, row["books"][str(Z)]) == [-N, N, -X, X, -Y]
                assert row["books"] == cases["controls"][str(i)]["single"]["books"]
        low, high = 3, 14
        for m, row in transcript:
            assert low < high and m == (low+high)//2
            result = compare(decode(chart, Z, row["books"][str(Z)]))
            if result == 0:
                low = high = m
            elif result < 0:
                high = m-1
            else:
                low = m+1
        assert low == high == size and len(transcript) <= 3
        count[len(transcript)] += 1
        for m, row in transcript:
            ledger(chart, row, bench["flight"], old["flight"], Z, 1)
            bracket(chart, row, t, ladder[m])
    print("Blind comparisons", dict(count), "indistinguishable at N", list(samples.values()))
    return count


def main():
    edge = R["load"]("edge.json.gz", "cff2f3179f302868bcdf9b24dbd27b422aabef6dcfdd74cf6d39ce6312c0e9b3")
    records = R["load"]("fork.json.gz", "3cf9794e733fa35593ce84b0d5c6cdbd0fbb97434795cb66b7603287baf22501")
    transfer = R["load"]("transfer.json.gz", "08d415eb75146d204a45eedda1ecba7acc85a908fdb401a53d4e6e2c1ebbcb35")
    prior = R["load"](OLD / "books.json.gz", "b7b09ce98c7d5ef7173ed5cda5cf52a6d9be223d9288f4e58347dd897e94ec3b")
    for p in ("0", "1"):
        chart = {int(k): pair for k, pair in edge[p]["chart"].items()}
        old = {a: prior[f"3/{p}/0"]["runs"][f"{a}/0/1"] for a in records[p]["bench"]}
        read(chart, records[p], transfer[p], old)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
