"""Compare two receipt totals to predict the number of repeated sources. See SIX_EXITS.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_carried_exits.py"))
X = run_path(str(HERE / "exit_work.py"))
J = run_path(str(HERE / "job_count.py"))
DIGEST = "de356bec356ab959aa4d4ca0e587c4a4e199784a4955ae9eea62e892f27f27e7"
OBS = (
    (836, 818, 814),
    (1281, 1263, 1281),
    (0, 0, 0),
    (470, 452, 456),
    (233, 215, 212),
    (382, 346, 308),
)


def count(a, b):
    n, r = divmod(a - b, 18)
    assert not r and n >= 0
    return n


def independent(links):
    """What did 1993 actually receive during the ten-grant test?"""
    before = J["archive"]("outside_work.json.gz", J["EXP"]["DIGEST"])
    test = J["archive"]("job_count.json.gz", J["DIGEST"])
    assert J["RUN"]["LOADS"][1] == (10,)
    jobs = {}
    for (rev, forms), (key, panel) in zip(before, test, strict=True):
        assert rev == key
        for i, branches in panel:
            sites = tuple(forms[i][0])
            got = len(J["receipts"](branches[1], 1993, links, rev))
            assert jobs.setdefault((rev, sites), got) == got
    assert len(jobs) == 8
    return jobs


def compare(rows, sites, initial, lab, links, slots):
    def take(start, centres, texts):
        marks = iter(texts)
        phase = start.copy()
        receipts = 0
        moved_back = Counter()
        for c in centres:
            moved, offset, rim = lab[c]
            inverse = {v: u for u, v in moved.items()}
            doors = {v: (phase[u] + offset[u]) % 3 for u, v in moved.items()}
            for s in sites:
                moved_back[inverse[s]] += 1
                p = X["walk"](next(marks), s, doors, links, slots, rim)
                receipts += len(p) - 1
            phase = {u: (doors[v] - offset[u]) % 3 for u, v in moved.items()}
        assert next(marks, None) is None
        return receipts, phase, moved_back

    pre, tests = rows
    _, start, _ = take(initial, (A["C"],) * 3, pre)
    fixed, up, down, control = [
        take(start, centres, texts)
        for centres, texts in zip(A["ARMS"], tests, strict=True)
    ]
    observed = count(fixed[0], up[0])
    assert count(fixed[0], down[0]) == observed
    assert up == down and up[1] == fixed[1]
    assert fixed[2] == Counter(sites * 6)
    targets = Counter()
    for s in sites:
        assert set(links[s]) <= start.keys()
        roll = [w for v in links[s] for w in links[v] if w != s]
        assert len(set(roll)) == 6
        targets.update(roll)
    assert up[2] == targets
    if sites:
        assert fixed[0] - control[0] != 18 * observed
    return observed, (fixed[0], up[0], control[0])


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert sha256((HERE / "CARRIED_PLAN.md").read_bytes()).hexdigest() == A["PLAN"]
    raw = decompress(A["PATH"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    _, links, hand, _, loads, _, stored = A["A"]["A"]["load"]()
    lab = A["devices"](links)
    jobs = independent(links)
    for (rev, trials), (key, rows) in zip(stored, json.loads(raw), strict=True):
        assert key == rev
        doors, _ = A["A"]["LAB"]["start"](links, hand, loads, trials, "low", False)
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        for i, (sites, records, result) in enumerate(
            zip(A["CASES"], rows, OBS, strict=True)
        ):
            n, counts = compare(records, sites, doors, lab, links, slots)
            assert counts == result and n == len(sites)
            if i >= 2:
                assert n == jobs[rev, sites]
            print(rev, sites, n, counts)


if __name__ == "__main__":
    check()
