"""Audit funding, matched receipts, exterior purchases and return to the calibrated response."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SHOT = run_path(str(HERE.parent / "read.py"))
P = run_path(str(HERE.parents[1] / "calibration" / "protocol.py"))
F = SHOT["F"]


def load(folder):
    return json.loads(gzip.decompress((folder / "books.json.gz").read_bytes()))


def exterior_signatures(page, charts):
    issues, receipts = Counter(), Counter()
    for key, raw in page.items():
        payer = int(key)
        outgoing, incoming = charts[key]
        for word in bytes.fromhex(raw):
            assert word < 6
            if word < 3:
                issues[payer, outgoing[word]] += 1
            else:
                receipts[incoming[word - 3], payer] += 1
    live = Counter({edge: n for edge, n in issues.items() if edge[1] != 33358365})
    assert live == receipts
    assert all(u == 33358340 for (u, v) in issues if v == 33358365)
    return issues


def assay(row, externals, charts):
    counts = Counter()
    for u, job in zip(externals, row, strict=True):
        turns = job["turns"]
        assert turns == [0] * (len(turns) - 1) + [8]
        edges = exterior_signatures(job["words"], charts)
        assert all(j == u for j, _ in edges)
        assert edges.total() == len(turns) - 1
        counts[u] = edges.total()
    return counts


def panel_read(panel, chart):
    flight = SHOT["signed"](panel["flight"], chart)
    jobs = SHOT["signed"](panel["payment"], chart)
    exterior = Counter()
    for i, turn in enumerate(panel["turns"]):
        catcher = i + 6
        assert not flight[catcher][0] and not jobs[catcher][1]
        b = 1 + len(flight[catcher][1])
        for st in turn:
            assert st == (0 if b >= 2 else 8)
            b += 1 if st == 8 else -1
        assert b == 1 and turn.count(0) == 3
        assert Counter(jobs[catcher][0]) == Counter(chart[catcher][0])
        assert jobs[i][1] == [catcher]
    for i in range(12, 24):
        assert not flight[i][0] and not flight[i][1] and not jobs[i][0]
        exterior[i] = len(jobs[i][1])
    assert list(exterior.values()) == [1] * 12
    return P["price_exit"](panel), exterior


def audit():
    archive = load(HERE)
    chart = SHOT["physical_chart"]()
    sites = load(HERE.parents[2])["sites"]
    externals = sites[12:]
    assert archive["collectors"] == [33358365] and (33358365 // 2) % 257 == 139
    standard = archive["standard"]
    all_jobs = exterior_signatures(standard["words"], archive["chart"])
    assert (
        all_jobs.total() == 180
        and all_jobs[33358340, 33358365] == standard["collector"] == 5
    )
    baseline = assay(archive["baseline"], externals, archive["chart"])
    assert baseline.total() == 0
    enrolled = {
        tuple(r["release"]): r["shot"]
        for r in load(HERE.parent)["cases"]
        if r["protocol"] == "early"
    }
    assert all(
        r["shot"] == enrolled[tuple(r["pair"])]
        for r in load(HERE.parents[1] / "calibration")
    )
    confirm = P["check_confirmation"]()
    route = P["R"]["corrections"](P["TARGET"])
    results = {}
    cutoff = []
    for r in archive["rows"]:
        key = tuple(r["pair"])
        shot = r["shot"]
        assert shot == enrolled[key]
        SHOT["check_shot"](shot, chart)
        arity = 12 - sum(SHOT["reading"](shot)[1])
        pair = SHOT["classify"](shot) if arity == 2 else key
        assert pair == key and len(pair) == arity
        _, post = F["predict"](P["TARGET"], pair)
        expected = () if r["omit"] else route[post]
        assert tuple(r["correction"]) == expected
        actual = Counter()
        for page in shot["windows"]:
            book = SHOT["signed"](page, chart)
            for i in range(12, 24):
                assert not book[i][0]
                actual[i] += len(book[i][1])
        assert list(actual.values()) == [1] * 12
        state = post
        for s, panel in zip(expected, r["restore"], strict=True):
            out, credit = panel_read(panel, chart)
            state, predicted = P["R"]["PORTS"][state, s]
            assert out == predicted
            actual.update(credit)
        prices = [panel_read(panel, chart) for panel in r["confirmation"]]
        assert len(prices) == len(P["CONFIRM"]) == 18
        readback = confirm[tuple(out for out, _ in prices)]
        assert readback == state
        assert (readback == P["TARGET"]) == (not r["omit"])
        first, second, last = r["funding"]
        assert first == [arity, sum(SHOT["reading"](shot)[1])]
        assert second == [
            len(expected),
            sum(turn.count(8) for p in r["restore"] for turn in p["turns"]),
        ]
        assert (
            last == [18, 198] and sum(c.total() for _, c in prices) == sum(last) == 216
        )
        cashed = assay(r["jobs"], externals, archive["chart"])
        assert [cashed[u] - baseline[u] for u in externals] == [
            actual[i] for i in range(12, 24)
        ]
        together = exterior_signatures(r["joint"], archive["chart"])
        payers = Counter()
        for (u, _), n in together.items():
            payers[u] += n
        assert payers == cashed
        assert r["basket"]["words"] == standard["words"]
        assert r["basket"]["collector"] == 5
        saved = []
        for dark, job in zip(standard["turns"], r["basket"]["turns"], strict=True):
            assert all(
                set(turn) <= {0, 8} and turn.count(0) == 15 and turn[-1] == 0
                for turn in (dark, job)
            )
            saved.append(dark.count(8) - job.count(8))
        assert saved == [actual[i] for i in range(12, 24)]
        funding = first[1] + sum(second)
        reading = (len(expected), funding, actual.total(), sum(saved) - funding)
        if r["omit"]:
            cutoff.append((key, reading))
        else:
            results[key] = reading
    assert cutoff == [((0, 1), (0, 10, 12, 2))]
    assert len(results) == 28 and results[()] == (0, 12, 12, 0)
    for p, (n, c, x, y) in results.items():
        assert y == len(p)
        if len(p) == 2:
            single1, single2 = (results[(k,)] for k in p)
            assert y == single1[3] + single2[3]
            gross = c + results[()][1] - single1[1] - single2[1]
            deposits = x + results[()][2] - single1[2] - single2[2]
            assert gross == deposits == (-60 if p[0] == p[1] else -72)
    assert {(results[(s,)]) for s in range(6)} == {(5, 71, 72, 1)}
    assert {results[p] for p in F["PAIRS"] if p[0] == p[1]} == {(5, 70, 72, 2)}
    assert {results[p] for p in F["PAIRS"] if p[0] != p[1]} == {(4, 58, 60, 2)}
    print(
        "All 21 classified pairs yield two spendable units after restoring the response."
    )
    print(
        "Double versus split: 70 versus 58 grants; 72 versus 60 in independently measured exterior purchasing power."
    )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
