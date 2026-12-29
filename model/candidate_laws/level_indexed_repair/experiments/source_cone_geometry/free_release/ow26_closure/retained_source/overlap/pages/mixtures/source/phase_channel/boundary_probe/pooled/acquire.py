"""Deliver two local measurements along enrolled links using mounted native issues."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PHASE = HERE.parents[1]
PREP = run_path(str(PHASE / "acquire.py"))
PEERS = run_path(str(HERE.parent / "peers.py"))
LAW = next(p for p in HERE.parents if (p / "SPEC.md").is_file())
pay = run_path(
    str(
        LAW
        / "experiments/particle_identification/propagation/ordinary_front/work/acquire.py"
    )
)["pay"]
READER = run_path(str(HERE / "read.py"))


def capture(width):
    from continuation import advance_reserved, reserve

    load = PEERS["load"]
    dates = load(PHASE / "dates.json.gz")[str(width)]["tests"]
    previous = load(HERE.parent / "books.json.gz")[str(width)]["runs"]
    rows = {}

    def measure(rig, cut, source, message, record):
        key = source + "/" + message
        loc, homes, give = (rig[k] for k in ("loc", "homes", "give"))

        homes_as_text = tuple(map(str, homes))
        path = [READER["named"](s, homes_as_text) for s in READER["ROUTE"]]
        sentinel = READER["named"](READER["SENTINEL"], homes_as_text)
        rails = [path[:6], path[5:][::-1]]  # right, left
        right, left = path[0], path[-1]
        z = READER["named"]("3759364096", homes_as_text)
        report = dates[key]["ordinary"]
        funded = []
        for i, (holder, author, stamp) in enumerate(report["meters"]):
            side, role = divmod(i, 3)
            observed, issuer = divmod(int(cut.page[loc(holder), (0, 7)[side]]), 1 << 32)
            assert issuer and homes[issuer - 1] == author and observed == stamp
            if role == observed - 2:
                funded.extend([holder] * 16)
        bank = give(cut, funded)
        assert record(cut, bank) == report["words"]
        survey = []
        for frozen in previous[key]["dates/ordinary"]["frames"]:
            end = give(bank, [z])
            fresh = record(bank, end)
            assert fresh == frozen
            survey.append(fresh)
            bank = end
        inputs = PEERS["survey"](survey)
        decisions = (0 in inputs[str(right)][:3], inputs[str(left)][1] == 1)
        assert len(inputs[str(right)]) >= 3
        assert bank.settled
        charts = {}
        for h in [*path, sentinel]:
            charts[h] = [homes[int(k)] for k in bank.a.priority[loc(h)]]

        def shot(bits, reverse=False, split=False):
            grants = {loc(h): 7 for h in [*path, sentinel]}
            device = reserve(bank, grants)
            advance_reserved(device, grants, limit=0)
            assert not device.remaining and sum(grants.values()) == 77
            for site in grants:
                version = int(bank.credit[site] + bank.debit[site])
                assert device.funding_log[site, version][-1] == 7
            entries = {h: int(bank.credit[loc(h)] + bank.debit[loc(h)]) for h in charts}

            def fresh(h):
                return [int(w) % 8 for w in device.words(loc(h))[entries[h] :]]

            def issue_until(h, dest, n):
                while n:
                    ticket = pay(device, loc(h))
                    assert ticket is not None
                    n -= ticket[1] == str(dest)

            def relay(h, prev, dest):
                # One positive receipt arms this once-only relay. Its first native
                # issue closes its input frame; that issue also counts as output.
                wanted = charts[h].index(prev) + 3
                assert wanted in fresh(h) and all(op >= 3 for op in fresh(h))
                first = pay(device, loc(h))
                assert first is not None
                words = fresh(h)
                count = words[: next(i for i, v in enumerate(words) if v < 3)].count(
                    wanted
                )
                assert count in (1, 2)
                issue_until(h, dest, count - (first[1] == str(dest)))

            for side in (1, 0) if reverse else (0, 1):
                rail = rails[side]
                if side == 0 and split:
                    assert bits[0]
                    issue_until(rail[0], rail[1], 1)
                    relay(rail[1], rail[0], rail[2])
                    issue_until(rail[0], rail[1], 1)
                    start = 2
                else:
                    issue_until(rail[0], rail[1], 1 + bits[side])
                    start = 1
                for i in range(start, len(rail) - 1):
                    relay(rail[i], rail[i - 1], rail[i + 1])

            incoming = fresh(0)
            assert all(charts[0].index(rail[-2]) + 3 in incoming for rail in rails)
            issue_until(0, sentinel, 1)
            assert charts[sentinel].index(0) + 3 in fresh(sentinel)
            issue_until(sentinel, 0, 1)
            assert fresh(0)[-1] == charts[0].index(sentinel) + 3
            return record(bank, device)

        modes = {
            "ordinary": shot(decisions),
            "other order": shot(decisions, reverse=True),
            "flip right": shot((not decisions[0], decisions[1])),
            "flip left": shot((decisions[0], not decisions[1])),
        }
        if key == "00/00":
            modes["both on"] = shot((True, True))
            modes["split right"] = shot((True, True), split=True)
        rows[key] = {
            "shots": modes,
            "opening": {h: int(bank.credit[loc(h)]) for h in charts},
        }

    prep = PREP["capture"](width, on_report=measure)
    return {"roster": prep["roster"], "rows": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(width): capture(width) for width in (3, 5)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced 132 paid comparisons including reversed dispatch and interrupted bursts."
    )
