"""Match the original gate, count the query debits and independently price the sale."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCKS = run_path(str(HERE.parent / "read.py"))


def load(p):
    with gzip.open(p) as f:
        return json.load(f)


def entries(words, chart):
    issues, credits = Counter(), Counter()
    hist = []
    for u, word in enumerate(words):
        row = []
        for c in bytes.fromhex(word):
            assert c < 6
            issue = c < 3
            j = chart[u][int(not issue)][c if issue else c - 3]
            assert j is not None
            (issues if issue else credits)[(u, j) if issue else (j, u)] += 1
            row.append((int(issue), j))
        hist.append(row)
    assert issues == credits
    return issues, hist


def survey(level):
    archive = load(HERE.parent / f"level{level}.json.gz")
    data = load(HERE / f"level{level}.json.gz")
    assert data["names"] == archive["names"] and data["chart"] == archive["chart"]
    chart = data["chart"]
    eq = archive["runs"]["equal"]
    cs = {
        i: CLOCKS["decode"](archive["books"][i], chart, [1] * 3, archive["span"])
        for i in set(eq)
    }
    openings = CLOCKS["SINGLE"]["roots"]()
    used = set()
    results = []
    for v in (0, 2, 4):
        sources = sorted({0, 2, 4} - {v})
        w = (v - 1) % 6
        receiver, motor, shop = v + 6, 12 + v // 2, w + 6
        for k, opening in enumerate(openings):
            archive_cases = [cs[eq[3 * k + s // 2]] for s in sources]
            if not all(d.get(v) == 3 for _, d in archive_cases):
                continue
            same = set()
            for src, (history, _) in zip(sources, archive_cases, strict=True):
                _, path = CLOCKS["SINGLE"]["strand"](history, opening, src)
                assert path[-2:] == (v, receiver) and len(path) == 4
                visited = path[1] == w
                query_answer = []
                for arm in ("original", "short", "no_query"):
                    key = f"{v}/{k}/{src}/{arm}"
                    used.add(key)
                    shot = data["runs"][key]
                    delay = shot["delay"]
                    probe = path[delay:]
                    assert len(probe) >= 2 and shot["entry"] == probe[0]
                    assert delay == ((1 if visited else 2) if arm == "short" else 0)
                    before, h = entries(shot["before"], chart)
                    motor_jobs = Counter({(motor, j): 4 for j in chart[motor][0]})
                    assert before == motor_jobs + Counter(zip(probe, probe[1:]))
                    assert h[receiver] == [(0, motor)] * 4 + [(0, v)]
                    same.add(shot["before"][receiver])
                    # What can this relay do after the science flight?
                    # Forecast its next issue independently from the previous ring books.
                    ready = (opening[w] + int(w in probe[:-1])) % 3
                    payee = ((w - 1) % 6, (w + 1) % 6, w + 6)[ready]
                    assert payee == (shop if visited else v)
                    issues, hq = entries(shot["query"], chart)
                    if arm == "no_query":
                        assert not issues
                    else:
                        assert issues == Counter([(receiver, v), (v, w), (w, payee)])
                        assert hq[w] == [(0, v), (1, payee)]
                        query_answer.append(
                            (shot["query"], shot["price"], shot["sale"])
                        )
                    # The seller started with one unit. When the first offer
                    # needs an extra grant, the archive records the price.
                    assert before[w, shop] == 0
                    price = int(issues[w, shop] == 0)
                    assert shot["price"] == price
                    sale, h_close = entries(shot["sale"], chart)
                    assert sale == Counter(
                        {(motor, j): 1 for j in chart[motor][0]}
                    ) + Counter([(shop, w)])
                    assert h_close[receiver] == [(0, motor)]
                    results.append((v, k, src, arm, price))
                assert query_answer[0] == query_answer[1]
            assert len(same) == 1
    assert used == set(data["runs"]) and len(results) == 36
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = survey(202)
    assert rows == survey(1)
    print("Matched opening and receiver pairs:", sorted({(v, k) for v, k, *_ in rows}))
    print("Later price by arm:", Counter((arm, p) for v, k, src, arm, p in rows))
