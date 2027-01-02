"""Compare two remote detectors on stopped copies of the 1486 balance test."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
METER = run_path(str(HERE / "balance_meter.py"))
FIRST = run_path(str(HERE / "acquire_parity.py"))
LEAF = run_path(str(HERE / "leaf_distance.py"))
DEFER, PROGRAMS = LEAF["DEFER"], LEAF["PROGRAMS"]


def capture(plan):
    lib = run_path(str(FIRST["SKY"] / "drives.py"))
    panel = lib["PANEL"]
    saved = METER["histories"]()
    stops = METER["T"]["load"](HERE / "all_balances.json.gz", METER["ALL"])
    original = {tuple(r[:6]): r for r in panel["records"]()}
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        sites = [int(idx[u]) for u in lib["T"]["U"]]
        ten = int(idx[10])

        def positions(b):
            return {u: int(b.credit[u] + b.debit[u]) for u in sites}

        def suffix(b, cuts):
            return [b.words(u)[cuts[u] :].tobytes().hex() for u in sites]

        before = positions(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and suffix(bank, before) == saved[key][0]
        begin = positions(bank)
        selected = {d: (p, x, y) for d, j, p, x, y in stops[int(key[0])][1] if j == 3}
        trials = []
        pairs = [(d, d - 1) for d in DEFER]
        cases = [v for pair in pairs for v in pair]
        if plan == "count":
            cases = range(101)
        elif plan == "presence":
            cases = (82, 83)
        for d in cases:
            # Withheld units remain outside the copy throughout the assay.
            child = reserve(bank, {ten: 103})
            advance_reserved(child, {ten: 103 - d}, limit=0, reverse=reverse)
            while positions(child)[ten] == begin[ten]:
                advance_reserved(child, limit=1, reverse=reverse)
            pos = positions(child)
            assert pos[ten] == begin[ten] + 3
            p, x, y = selected[d]
            assert [pos[u] - begin[u] for u in sites] == p
            assert suffix(child, begin) == [
                v[: 2 * k] for v, k in zip(saved[key][3], p, strict=True)
            ]
            advance_reserved(child, reverse=reverse)
            assert child.settled and suffix(child, pos) == x
            if plan == "feedback":
                trial, history, steps = child, (), []
                while history in LEAF["POLICY"]:
                    u = LEAF["POLICY"][history]
                    site = int(idx[u])
                    cuts = positions(trial)
                    trial = reserve(trial, {site: 1})
                    advance_reserved(trial, [site], reverse=reverse)
                    assert trial.settled and trial.remaining == {ten: d}
                    assert trial.funding_log[site, cuts[site]][-1] == 1
                    seq = suffix(trial, cuts)
                    steps.append([u, seq])
                    total = (history[-1] if history else 0) + sum(LEAF["signal"](seq))
                    history += (total,)
                trials.append([d, steps])
                continue
            readings = []
            programs = {"count": ((23,) * 5,), "presence": ((23,) * 6,)}
            for program in programs.get(plan, PROGRAMS):
                actions = [int(idx[u]) for u in program]
                trial = reserve(child, Counter(actions))
                record = []
                for u in actions:
                    cuts = positions(trial)
                    advance_reserved(trial, [u], reverse=reverse)
                    assert trial.settled
                    assert trial.funding_log[u, cuts[u]][-1] == 1
                    record.append(suffix(trial, cuts))
                assert trial.remaining == ({ten: d} if d else {})
                readings.append(record)
            if plan == "fixed":
                assert readings[0][0] == y
            trials.append([d, *readings])
        if reverse:
            assert results[key] == trials
        else:
            results[key] = trials
        print(key, "reverse", reverse, "cases", len(trials), flush=True)

    for row in lib["T"]["acquire"](
        jobs=FIRST["KEYS"], orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == original[tuple(row[:6])]
    return [[key, results[key]] for key in FIRST["KEYS"]]


def replay(name, plan):
    raw = json.dumps(capture(plan), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / name
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    replay("presence_replies.json.gz", "presence")
    replay("count_replies.json.gz", "count")
    replay("feedback_replies.json.gz", "feedback")
    replay("distance_replies.json.gz", "fixed")
