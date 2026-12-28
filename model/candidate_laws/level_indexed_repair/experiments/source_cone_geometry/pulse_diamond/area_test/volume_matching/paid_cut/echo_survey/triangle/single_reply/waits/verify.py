"""Read the two local waits and their paid returns from three sparse journals."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6]))
from read import CUT, after_source, book, load  # noqa:E402

sys.path.insert(0, str(CUT.parents[1]))
from three_phase import bright  # noqa:E402


def expand(h, words, state):
    local = state[h]
    credit = local["credit"]
    entry = credit + local["debit"]
    ordinals = {}
    rows = []
    for w in words:
        entry += 1
        op = w & 7
        if op >= 3:
            credit += 1
            issuer = local["priority"][op - 3]
            side = state[issuer]["near"].index(h)
        else:
            issuer = h
            side = op
        n = ordinals.get((issuer, side), state[issuer]["sent"][side]) + 1
        ordinals[issuer, side] = n
        rows.append(
            dict(
                home=h,
                entry=entry,
                credit=credit,
                ticket=[issuer, side, n],
                opcode=op,
                payload=w >> 3,
            )
        )
    return rows


def compare_date(row, old):
    assert all(row[k] == old[k] for k in ("home", "entry", "credit", "ticket"))
    assert row["opcode"] % 3 == old["doorOrReceiveSlot"]


def clock_step(left, right):
    readings = []
    for record in (left, right):
        credit = record["credit"]
        (sector,) = [k for k in range(3) if bright(0, credit, 1, k)]
        assert sector == credit % 3
        readings.append([record["entry"], credit, credit // 3, sector])
    return dict(endpoints=readings, modularIncrements=right["credit"] - left["credit"])


def run():
    source = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): s for h, s in source["sites"].items()}
    sparse = load(HERE / "books.json.gz")
    prior = json.loads((HERE.parent / "records.json").read_text())
    out = {}
    clocks = {}
    for m in (10, 11):
        state = after_source(
            sites, book(source["modes"]["location"]["runs"][str(m)]["words"])
        )
        for flag in (0, 1, 2, 3):
            raw = book(sparse[f"{m}/{flag}"])
            rows = {h: expand(h, r, state) for h, r in raw.items()}
            assert set(rows) == {312, 444, 724}
            readings = {}
            for j, h in enumerate((312, 444)):
                req = 1 << (2 * j)
                resp = req << 1
                origin = prior[f"{m}/{h}/724"]
                if not flag & (1 << j):
                    assert all(
                        not (r["payload"] & (req | resp))
                        for rr in rows.values()
                        for r in rr
                    )
                    continue
                sender = rows[h]
                receiver = rows[724]
                enrollment = next(
                    r for r in sender if r["entry"] == origin["start"]["entry"]
                )
                compare_date(enrollment, origin["start"])
                issue = next(
                    r
                    for r in sender
                    if r["entry"] > enrollment["entry"] and r["opcode"] < 3
                )
                assert issue["payload"] & req
                heard = next(
                    r for r in receiver if r["opcode"] >= 3 and r["payload"] & req
                )
                reply = next(
                    r
                    for r in receiver
                    if r["entry"] > heard["entry"] and r["opcode"] < 3
                )
                assert reply["payload"] & resp
                back = next(
                    r for r in sender if r["opcode"] >= 3 and r["payload"] & resp
                )
                answers = dict(
                    requestIssue=issue,
                    requestReceipt=heard,
                    replyIssue=reply,
                    returnReceipt=back,
                )
                for k, r in answers.items():
                    compare_date(r, origin[k])
                readings[h] = dict(
                    **answers,
                    waitEntries=reply["entry"] - heard["entry"],
                    waitCredits=reply["credit"] - heard["credit"],
                )
            if flag == 3:
                assert (
                    readings[444]["replyIssue"]["entry"]
                    < readings[312]["requestReceipt"]["entry"]
                )
                steps = {
                    h: clock_step(r["requestReceipt"], r["replyIssue"])
                    for h, r in readings.items()
                }
                assert steps[312] == dict(
                    endpoints=[[3883, 1940, 646, 2], [3884, 1940, 646, 2]],
                    modularIncrements=0,
                )
                assert steps[444] == dict(
                    endpoints=[[3878, 1938, 646, 0], [3879, 1938, 646, 0]],
                    modularIncrements=0,
                )
                cut = [r for r in rows[444] if 4103 <= r["entry"] <= 4105]
                assert [(r["opcode"], r["credit"]) for r in cut] == [
                    (3, 2050),
                    (2, 2050),
                    (5, 2051),
                ]
                at444 = clock_step(cut[0], cut[-1])
                assert at444 == dict(
                    endpoints=[[4103, 2050, 683, 1], [4105, 2051, 683, 2]],
                    modularIncrements=1,
                )
                clocks[m] = dict(waitsAt724=steps, positiveAt444=at444)
            out[f"{m}/{flag}"] = readings
    assert out["10/3"] == out["11/3"]
    assert clocks[10] == clocks[11]
    out["installedDial"] = clocks
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    text = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    p = HERE / "records.json"
    if args.record:
        p.write_text(text)
    else:
        assert p.read_text() == text
