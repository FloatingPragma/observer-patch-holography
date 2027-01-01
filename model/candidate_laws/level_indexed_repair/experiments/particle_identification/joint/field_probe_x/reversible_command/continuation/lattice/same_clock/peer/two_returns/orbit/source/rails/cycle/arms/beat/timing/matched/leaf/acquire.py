"""Fund C3 only on a newly completed payment or delivery in its own book."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
A, work = BASE["A"], BASE["work"]
BEAT = run_path(str(HERE.parents[2] / "check.py"))
MODES = {"none": (0, 1), "one": (1, 1), "two": (2, 1), "wait": (2, 2)}


def trial(app, ids, i, split, mode, j, reverse):
    p, h, leaf = ids[0], ids[1], ids[10]
    doses = [1] * (1 if i % 3 else 2) + ([1, 1] if split else [2])
    after_issue = dict(enumerate(doses, start=i))
    test, offset = MODES[mode]
    total = sum(doses) + test
    b = A["reserve"](A["Settlement"](app), {leaf: total})
    meters = []
    needed = {"two": 2, "none": 11}.get(mode, 0) if app.bea == h else 0
    while b.remaining or len(meters) < needed:
        assert not b.settled
        before, prior = b.debit[leaf], b.credit[leaf]
        buyers = b.debit[[p, h]]
        b.advance(limit=1, reverse=reverse)
        # Stops use matched copies. No buyer reading chooses a grant.
        if needed and mode == "none" and buyers[1] < b.debit[h] == 3 * j:
            assert not b.remaining
            meters = [work(b, ids, u) for u in range(11)]
        if mode == "two" and buyers[0] < b.debit[p] == 3 * (j + 2 + len(meters)):
            assert not b.remaining
            meters.append(work(b, ids, 1))
        if b.debit[leaf] > before and b.debit[leaf] in after_issue:
            dose = after_issue.pop(b.debit[leaf])
            A["advance_reserved"](b, {leaf: dose}, limit=0)
        if test and prior < b.credit[leaf] == i + offset:
            assert not after_issue
            A["advance_reserved"](b, {leaf: test}, limit=0)
    b.advance(reverse=reverse)
    assert not after_issue and b.settled and not b.remaining
    assert (b.stock[ids] == 1).all() and b.stock[app.sink] == 2048 + total
    words = [b.words(u).tobytes().hex() for u in ids]
    reports = [b.front[k, : b.credit[u]].tolist() for k, u in enumerate((p, app.bea))]
    log = [[n, d] for (u, n), (d,) in b.funding_log.items() if u == leaf]
    return words, reports, meters, log


def record(lab, k):
    app = BASE["T"]["TERM"]["BASE"]["opening"](lab)
    i, j = (3 + 3 * k, 22 + 21 * k) if lab["side"] == 1 else (1 + 3 * k, 12 + 21 * k)
    archive = {}
    for mode in MODES:
        for split in (0, 1):
            reports = []
            for v in (1, 2, 4, 7, 9) if mode != "two" else (1,):
                args = (replace(app, bea=lab["ids"][v]), lab["ids"], i, split, mode, j)
                result = trial(*args, False)
                assert result == trial(*args, True)
                words, marks, meters, log = result
                if v == 1:
                    original, stops, grants = words, meters, log
                assert original == words and grants == log
                reports.append(marks)
            full = json.dumps(
                [words, reports, stops], sort_keys=True, separators=(",", ":")
            ).encode()
            group = {"words": words, "front": reports[0]}
            dates, _ = BEAT["buyer"](lab, group, 0, 570)
            _, (c, _) = BEAT["buyer"](lab, group, 1, 570)
            jobs = [
                len(bytes.fromhex(s.get(str(u if mode == "none" else 1), "")))
                for u, s in enumerate(stops)
            ]
            archive[mode + str(split)] = [
                log,
                list(dates[j + 1 : j + 4]),
                list(c[j - 1 : j + 2]),
                jobs,
                sha256(full).hexdigest(),
            ]
    return archive


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    source = decompress((HERE.parents[2] / "free.json.gz").read_bytes())
    assert sha256(source).hexdigest() == BEAT["HASH"]
    data = []
    for lab in json.loads(source):
        if lab["side"] == lab["extension"]:
            data.append([record(lab, k) for k in (2, 3)])
            print(len(data), lab["level"], lab["side"], flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "leaf.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
