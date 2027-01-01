"""How many signed books does one variable path count require?"""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "paths.py"))
B, PLAN = P["B"], P["PLAN"]
DOC = HERE / "pairs.json.gz"
DIGEST = "bb918f9caeab3bc078afb043425225e5414f3e8a1a88a52bfc6c91f8f2415dd1"


def orders(gate):
    _, move, routes, states, last = B["Q"]["census"]()
    prefix, stops, used = [], [], Counter()
    current = B["U"]
    for reverse in (False, True):
        for t in range(4):
            p = P["column"](gate, 1, t)
            buyer = p[0][0]
            s = min(s for s in states if routes[s, buyer][0] == p)
            assert routes[s, gate][0] == (p[-1],)
            assert routes[move[s][gate], buyer][0] == P["column"](gate, 2, t)
            assert move[move[s][gate]][buyer] == move[move[s][buyer]][gate]
            steps = PLAN["prefix_to"](current, move, s)
            stops.append(len(prefix) + len(steps))
            pair = [gate, buyer]
            if reverse != (t in (1, 2)):
                pair.reverse()
            for u in steps + pair:
                used[current, u] += 1
                prefix.append(u)
                current = move[current][u]
    k = max(used.values()) + 1
    base = PLAN["cycle"](move, states, prefix, [k] * 4)
    counts, _, _ = PLAN["analyze"](base, move, routes, last)
    assert len(counts) == 216 and set(counts.values()) == {k}
    programs = [base]
    for group in (stops[:4], stops[4:]):
        arm = base.copy()
        for i in group:
            arm[i], arm[i + 1] = arm[i + 1], arm[i]
        programs.append(arm)
    return programs


def acquire():
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    archive = [
        [bank["acquire"]([*bank["F"]["WARM"], *p, *p]) for p in orders(g)]
        for g in P["LEAVES"]
    ]
    return json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()


def direct(panel, g, hub, leaf):
    """Count on a pair of books, after warm-up. Match by directed ordinal."""
    first = P["column"](g, 1, 0)[-1][1]
    issued = [
        i == 0 or hub[i - 1] < 3
        for i, d in enumerate(hub)
        if d < 3 and panel["doors"]["0"][d] == g
    ]
    received = [
        leaf[i + 1] == first
        for i, r in enumerate(leaf)
        if r >= 3 and panel["incoming"][str(g)][r - 3] == 0
    ]
    return sum(a and b for a, b in zip(issued, received, strict=True))


def check():
    panel, *args = B["Q"]["census"]()
    G, paths = P["census"](panel, *args)
    raw = gzip.decompress(DOC.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert acquire() == raw
    R = P["PASS"]["LOC"]["R"]
    warm = R["book"](R["WARM"])["books"]
    for new, archive in ((False, gzip.decompress(P["DOC"].read_bytes())), (True, raw)):
        for g, banks in zip(P["LEAVES"], json.loads(archive), strict=True):
            plans = orders(g) if new else P["orders"](g)[0]
            k = len(plans[0]) // 216
            assert len(banks) == 3
            base = Counter({p: k * m for p, m in paths.items()})
            for j, (b, plan) in enumerate(zip(banks, plans, strict=True)):

                def book(u):
                    i = panel["sites"].index(u)
                    assert b["books"][i].startswith(warm[i])
                    return bytes.fromhex(b["books"][i][len(warm[i]) :])

                delta = {}
                for leaf in P["LEAVES"]:
                    n = direct(panel, leaf, book(0), book(leaf))
                    assert n % 2 == 0
                    delta[leaf] = n // 2 - 6 * k
                    assert delta[leaf] == ((0, 1, -1)[j] if leaf == g else 0)
                predicted = Counter({p: k * m for p, m in paths.items()})
                for leaf, x in delta.items():
                    for p, v in P["variation"](leaf).items():
                        predicted[p] += x * v
                result = P["read"](panel, b)
                P["clock_measurement"](*result, G, k)
                assert result[0] == predicted
                if j:
                    changed = g if new else 0
                    for i, u in enumerate(panel["sites"]):
                        assert (b["books"][i] != banks[0]["books"][i]) == (u == changed)

                        def funding(bank):
                            return [x for x in bank["funding"] if x[0] == u]

                        if u != changed:
                            assert funding(b) == funding(banks[0])
                    P["change"](base, result[0], g, j - 1, False)
                rows = list(P["W"]["G"]["routes"](panel, b))[6:]
                assert [v[0] for v, _, _ in rows] == plan + plan
            print(
                g,
                "only",
                g if new else 0,
                "varies,",
                k,
                "copies, three correct predictions",
            )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for the nine new banks.")
    check()
