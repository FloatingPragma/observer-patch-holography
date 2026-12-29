"""Recover admitted work in nested contact balls before the moving unit clears."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SILENT = {4, 43}


def transfers(h, words, sites):
    for w in bytes.fromhex(words):
        k = w & 7
        assert k < 6
        if k < 3:
            yield h, sites[h]["near"][k], w >> 3
        else:
            yield sites[h]["priority"][k - 3], h, w >> 3


def price(h, packet, sites):
    assert packet["status"] == 8
    words = packet["words"]
    assert set(map(int, words)).isdisjoint(SILENT)
    all_notes = {int(k): list(transfers(int(k), v, sites)) for k, v in words.items()}
    assert all(u == h for notes in all_notes.values() for u, _, _ in notes)
    peers = sites[h]["near"]
    if h in SILENT:
        assert set(peers).isdisjoint(SILENT) and set(all_notes) <= set(peers)
        return sum(len(notes) for notes in all_notes.values())
    issues = all_notes.get(h, [])
    for p in set(peers) - SILENT:
        assert [e for e in issues if e[1] == p] == all_notes.get(p, [])
    return len(issues)


def read_cut(words, sites, balls, delta):
    assert set(map(int, words)).isdisjoint(SILENT)
    notes = {int(h): list(transfers(int(h), w, sites)) for h, w in words.items()}
    inventory = {}
    for h, events in notes.items():
        inventory[h] = sum((1 if h == v else -1) for u, v, _ in events)
    inventory.update(delta)  # independent post-minus-pre spending at these homes
    rows = []
    for region in balls:
        out = inside = 0
        for h, events in notes.items():
            for u, v, _ in events:
                if (u in region) == (v in region):
                    continue
                local, other = (u, v) if u in region else (v, u)
                reporter = local if local not in SILENT else other
                assert reporter not in SILENT
                if h != reporter:
                    continue
                if u in region:
                    out += 1
                else:
                    inside += 1
        retained = sum(n for h, n in inventory.items() if h in region)
        rows.append(
            dict(
                outward=out,
                inward=inside,
                netOut=out - inside,
                retained=retained,
                admitted=out - inside + retained,
            )
        )
    return rows


def verify(phase):
    survey = run_path(str(phase.parents[3] / "limit.py"))["survey"]
    _, sites, cuts, *_ = next(r for r in survey["cases"]() if r[0] == "1500/10/annulus")
    balls = [cut[0] for cut in cuts[:9]]
    assert all(balls[i] < balls[i + 1] for i in range(8))
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        archive = json.load(f)
    results = {}
    for m, trial in archive.items():
        baseline = {int(h): price(int(h), p, sites) for h, p in trial["before"].items()}
        results[m] = {}
        for name, case in trial["cases"].items():
            after = {int(h): price(int(h), p, sites) for h, p in case["after"].items()}
            delta = {h: n - baseline[h] for h, n in after.items()}
            rows = read_cut(case["words"], sites, balls, delta)
            shells = [
                r["admitted"] - (rows[i - 1]["admitted"] if i else 0)
                for i, r in enumerate(rows)
            ]
            challenge = {int(h): n for h, n in case["challenge"].items()}
            assert [r["admitted"] for r in rows] == [
                sum(n for h, n in challenge.items() if h in ball) for ball in balls
            ]
            assert all(n >= 0 for n in shells)
            entries = list(transfers(24, case["words"].get("24", ""), sites))
            assert not entries or len(entries) == 1 and entries[0][1] == 24
            receipt = (
                dict(
                    payer=entries[0][0],
                    credit=trial["credit24"] + 1,
                    page=trial["page24"] + 1,
                    payload=entries[0][2],
                )
                if entries
                else None
            )
            results[m][name] = dict(
                prePrice=baseline,
                postPrice=after,
                delta=delta,
                comparisons=rows,
                admissionsByShell=shells,
                receivedAt24=receipt,
            )
        r = results[m]
        assert [
            (
                r[k]["comparisons"][6]["netOut"],
                r[k]["comparisons"][6]["retained"],
                r[k]["comparisons"][6]["admitted"],
            )
            for k in ("blank", "from4", "from43", "alsoStored43")
        ] == [(0, 0, 0), (0, 1, 1), (-1, 1, 0), (0, 1, 1)]
        assert (
            r["from4"]["admissionsByShell"][6:8],
            r["from43"]["admissionsByShell"][6:8],
            r["alsoStored43"]["admissionsByShell"][6:8],
        ) == ([1, 0], [0, 1], [1, 1])
        # Redacting the independent 43 spending test loses precisely the added silent deposit.
        a, b = (trial["cases"][k] for k in ("from4", "alsoStored43"))
        assert a["words"] == b["words"]
        assert all(a["after"][k] == b["after"][k] for k in ("4", "24"))
        assert price(43, b["after"]["43"], sites) == 1 + price(
            43, a["after"]["43"], sites
        )
    assert set(archive) == {"10", "11"} and all(len(x) == 4 for x in results.values())
    return results


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--phase", type=Path)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Run with assertions.")
    phase = args.phase or next(p for p in HERE.parents if p.name == "phase")
    raw = json.dumps(verify(phase.resolve()), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        "Verified all nine shell admissions on eight nonterminal cuts, with both donor books absent."
    )
