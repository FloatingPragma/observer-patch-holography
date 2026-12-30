"""Cross-survey the first five distinct sites at launch and the fifth landing."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CROSS = run_path(str(HERE / "acquire.py"))
LIVE, CLOCK, N = (CROSS[k] for k in ("LIVE", "CLOCK", "N"))


def acquire():
    chart, panel, _, specimens = CLOCK["specimens"](2)
    native = LIVE["load"](HERE.parents[1] / "books.json.gz")["2"]["records"]
    target = panel[2]
    records = {}
    for key in ("26/1", "268/1"):
        bank = specimens[key][2]
        for q in (258, 440, 78):
            words = native[key][str(q)]["words"]
            path, _ = LIVE["R"]["flight"](words, q, chart, bank.a.sink)
            visited = [q]
            for stop, (_, _, v) in enumerate(path, 1):
                assert v != bank.a.sink
                if v not in visited:
                    visited.append(v)
                if len(visited) == 5:
                    break
            assert len(visited) == 5 and target not in visited
            sites = sorted([target, *visited])
            watched = set(sites) | {v for h in sites for v in chart[h][0] if v in chart}
            trial = N["reserve"](bank, {q: 1})
            N["advance_reserved"](trial, {q: 1}, limit=0)
            cuts = []
            for k in range(stop + 1):
                if k == 0 or k == stop:
                    prefix = LIVE["pages"](bank, trial, chart)
                    assert (
                        LIVE["R"]["flight"](prefix, q, chart, bank.a.sink)[0]
                        == path[:k]
                    )
                    books = LIVE["survey"](trial, sites, watched)
                    for h in sites:
                        child = LIVE["purchase"](trial, {h: 384})
                        books[f"{h}/384"] = LIVE["pages"](trial, child, watched)
                    cuts.append({"prefix": prefix, "books": books})
                if k < stop:
                    payer = path[k][0]
                    issued = int(trial.debit[payer])
                    while trial.debit[payer] == issued:
                        assert not trial.settled
                        trial.advance(limit=1)
            records[f"{key}/{q}"] = {"sites": sites, "cuts": cuts}
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a new archive.")
    CLOCK["LAB"]["archive"](HERE / "longer.json.gz", acquire(), bool(sys.argv[1:]))
