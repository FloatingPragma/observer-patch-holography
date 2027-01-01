"""Two local counters admit the grants. No receipt or issue at the buyers sets a cut."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
A = PARENT["A"]
OPEN = PARENT["T"]["TERM"]["BASE"]["opening"]
MENU = "aAbBcC"
TRAIN = "aCCccCBcBBCbcbBbbCAcABAbAACacaBabaAaa"
SCHEDULES = [v * 24 for v in MENU] + [TRAIN, TRAIN.swapcase()]


def release(app, ids, prep, tests, reverse, measure):
    p, h, near, middle = [ids[i] for i in (0, 1, 6, 7)]
    budget = Counter({middle: len(prep), near: sum(tests)})
    b = A["reserve"](A["Settlement"](app), budget)
    source = probe = 0
    meters = []
    version = []
    due = None
    while probe < len(tests) or due:
        assert not b.settled
        b.advance(limit=1, reverse=reverse)
        # Meter the next two completed H intakes after each probe.
        # The meter is a copy and never controls a subsequent admission.
        if due and b.debit[p] == due:
            meters[-1].append(PARENT["work"](b, ids, 1))
            due = due + 3 if len(meters[-1]) == 1 else None
        if source < len(prep):
            early = prep[source]
            now = b.credit[middle] if early else b.debit[middle]
            target = 2 + (8 if early else 9) * source
            assert now <= target
            if now == target:
                A["advance_reserved"](b, {middle: 1}, limit=0)
                source += 1
        if probe < len(tests):
            target = 7 + 21 * probe
            assert b.debit[near] <= target
            if b.debit[near] == target:
                if measure:
                    assert due is None
                    meters.append([])
                    due = int(b.debit[p]) + 3
                    # At selected trials count the remaining jobs everywhere.
                    if probe in (0, 1, len(tests) - 1):
                        version.append(
                            [probe, [PARENT["work"](b, ids, u) for u in range(11)]]
                        )
                if tests[probe]:
                    A["advance_reserved"](b, {near: tests[probe]}, limit=0)
                probe += 1
    assert source == probe and not b.remaining
    b.advance(reverse=reverse)
    assert b.settled and b.stock[app.sink] == 2048 + sum(budget.values())
    assert (b.stock[ids] == 1).all()
    grants = sorted(
        [ids.index(i), int(n), list(d)] for (i, n), d in b.funding_log.items()
    )
    words = [b.words(u).tobytes().hex() for u in ids]
    dates = [b.front[i, : b.credit[u]].tolist() for i, u in enumerate((p, app.bea))]
    return words, grants, dates, meters, version


def panel(lab):
    app = OPEN(lab)
    ids = lab["ids"]
    data, pages = [], []

    def save(word):
        # The same stopped job often occurs in several runs.
        if word not in pages:
            pages.append(word)
        return pages.index(word)

    for code in SCHEDULES:
        prep = [x.islower() for x in code]
        tests = ["abc".index(x.lower()) for x in code]
        row = {"code": code}
        for peer in (1, 2, 4, 7, 9) if not any(tests) else (1, 7):
            opened = replace(app, bea=ids[peer])
            args = opened, ids, prep, tests
            result = release(*args, False, peer == 1)
            assert release(*args, True, peer == 1) == result
            words, grants, dates, meters, version = result
            assert row.setdefault("words", words) == words
            assert row.setdefault("grants", grants) == grants
            row[str(peer)] = dates
            if peer == 1:
                row["bills"] = [[save(x), save(y)] for x, y in meters]
                row["cuts"] = [[i, [save(w) for w in ws]] for i, ws in version]
        data.append(row)
        print(lab["level"], lab["reverse_priority"], code[:5], flush=True)
    return dict(records=data, pages=pages)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    root = HERE.parents[2]
    raw = decompress((root / "free.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(root / "check.py"))["HASH"]
    cases = [
        panel(lab) for lab in json.loads(raw) if lab["side"] == lab["extension"] == 2
    ]
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "local.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
