"""Send either a signal-strength result or a phase result to the same neighbour."""

from pathlib import Path
from itertools import groupby
from runpy import run_path
from hashlib import sha256
import json
import sys
from gzip import decompress

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "phase_pair.py"))
FILE = HERE / "phase_power.json.gz"


def answers(front):
    delta = front[7] - front[5]
    return ((delta - 3) ** 2 == 1, delta > 3)


def intake(bank, pay, h, v, rev, sites, record):
    """Inspect the mounted issue separately from the following ordinary visit."""
    from copy import deepcopy

    level, _, _, flip, _, marks, hcut, wcut, local, trials = record
    assert bank.front[1, : int(bank.credit[h])].tolist() == marks
    assert bank.words(h).tobytes().hex() == hcut
    assert bank.words(v).tobytes().hex() == wcut
    early = deepcopy(bank)
    ticket = pay(early, h)
    assert ticket and len(early.words(v)) == 14
    assert len(early.words(h)) == 15
    assert early.words(v)[13] == ticket[3]
    assert len(bank.words(v)) == 13
    for run in (bank, early):
        run.advance(limit=1, reverse=rev)
        assert len(run.words(v)) == 15
        assert run.words(h)[14] == ticket[2]
    ordinary = bank.words(v).tobytes()
    mounted = early.words(v).tobytes()
    assert bytes.fromhex(local[2]).startswith(ordinary)
    assert ordinary[13] < ordinary[14]
    assert mounted[13] == ticket[3] and set(mounted[13:]) == set(ordinary[13:])
    changed = {i for i in sites if bank.words(i).tobytes() != early.words(i).tobytes()}
    assert changed == ({v} if flip == (level == 202) else set())
    for action, ww, hh in trials:
        assert bytes.fromhex(ww).startswith(mounted if action else ordinary)
        assert bytes.fromhex(hh).startswith(bank.words(h).tobytes())


def acquire(cuts=False):
    from copy import deepcopy

    lab = P["LAB"]
    runner = run_path(str(HERE / "acquire.py"))
    mount = run_path(str(HERE.parents[4] / "openRSI/commands/mark_native.py"))["mount"]
    pay = runner["SP"]["ACQ"]["PAY"]
    rows = []
    records = iter(load()) if cuts else None
    tables = list(lab["designs"](6))
    for level, rev in ((202, False), (202, True), (5, False)):
        _, _, rings, chart, sites = lab["layout"](level)
        a, b = P["readers"](rings)["LM"]
        witness = rings[1][4]
        for j in range(4, 8):
            base, nodes, _ = runner["prepare"](
                level, rev, chart, sites, rings, "---", tables[j - 1]
            )
            for flip in (False, True):
                priority = base.a.priority[:, ::-1].copy() if flip else base.a.priority
                op, at = mount(base.a, nodes, (b, b, a, b, a), priority)
                first = type(base)(op)
                h, v = at[b], at[witness]
                for setting in ("ff-", "-f-", "of-"):
                    bank = deepcopy(first)
                    for u, z in lab["LAB"]["opening"](rings, setting):
                        ticket = pay(bank, at[u])
                        assert ticket and tuple(map(int, ticket[:2])) == (u, z)
                    while bank.credit[h] < 8:
                        assert not bank.settled
                        bank.advance(limit=1, reverse=rev)
                    if cuts:
                        record = next(records)
                        assert record[:5] == [level, rev, j, flip, setting]
                        intake(bank, pay, h, v, rev, at.values(), record)
                        rows.append(True)
                        continue
                    stop = int(bank.credit[h])
                    received = bank.front[1, :stop].tolist()
                    before = bank.words(v).tobytes().hex()
                    prefix = bank.words(h).tobytes().hex()
                    trials = []
                    for fire in answers(received):
                        trial = deepcopy(bank)
                        ticket = pay(trial, h) if fire else None
                        fired = list(map(int, ticket)) if ticket is not None else None
                        trial.advance(reverse=rev)
                        assert trial.settled
                        trials.append(
                            [
                                fired,
                                trial.words(v).tobytes().hex(),
                                trial.words(h).tobytes().hex(),
                            ]
                        )
                    bank.advance(reverse=rev)
                    assert bank.settled
                    local = [
                        bank.words(at[u]).tobytes().hex()
                        for u in (a, rings[1][0], witness)
                    ]
                    rows.append(
                        [
                            level,
                            rev,
                            j,
                            flip,
                            setting,
                            received,
                            prefix,
                            before,
                            local,
                            trials,
                        ]
                    )
            print(level, rev, j, len(rows), flush=True)
    if cuts:
        assert len(rows) == 72 and next(records, None) is None
        return
    return json.dumps(rows, separators=(",", ":")).encode()


DIGEST = "2a6d28ae55ca0ee8b5381b4ed25994233608be62aaee1ac8b23a55200d554001"


def load():
    data = decompress(FILE.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    return json.loads(data)


def difference(a, b):
    return next(
        (i for i, (x, y) in enumerate(zip(a, b), 1) if x != y),
        0 if a == b else min(len(a), len(b)) + 1,
    )


def source_ends(page):
    # Close at the next signed issue. A last, unclosed intake cannot earn a mark.
    total = 0
    opened = False
    for incoming, ops in groupby(page, lambda q: q >= 3):
        if incoming:
            total += len(list(ops))
            opened = True
        elif opened:
            yield total
            opened = False


def check():
    rows = iter(load())
    for level, rev in ((202, False), (202, True), (5, False)):
        _, _, rings, chart, _ = P["LAB"]["layout"](level)
        _, h = P["readers"](rings)["LM"]
        v = rings[1][4]
        for j in range(4, 8):
            for flip in (False, True):
                slot = 3 + chart[v][1].index(h)
                if flip:
                    slot = 8 - slot
                strength, phase, blank = [], [], []
                starts = set()
                hits = []
                for s, d in (("ff-", 2), ("-f-", 3), ("of-", 4)):
                    lev, z, num, f, setting, front, word, before, local, trials = next(
                        rows
                    )
                    assert (lev, z, num, f, setting) == (level, rev, j, flip, s)
                    starts.add((word, before))
                    assert len(front) == 8 and front[7] - front[5] == d
                    assert len(before) == 26 and len(word) == 28
                    left, middle, quiet = map(bytes.fromhex, local)
                    assert quiet.startswith(bytes.fromhex(before))
                    stops = tuple(x for x in source_ends(left) if x <= front[7])
                    assert stops == ((1, 2, 3) if s == "ff-" else (2, d))
                    assert front[5] == int(s == "ff-") and front[7] == stops[-1]
                    assert all(x == 0 or x in stops for x in front) and 2 not in front
                    assert sum(P["work"](left[int(s == "ff-") :])[:2]) == d
                    for index, (page, mode) in enumerate(
                        ((left, s[0]), (middle, s[1]))
                    ):
                        free = page[int(mode == "f") :]
                        counts = P["work"](free)
                        if level == 5 and j == 6 and s == "ff-" and index == 0:
                            assert counts == (1, 1, 2, 2, 1, 1, 2, 1)
                        else:
                            assert P["classify"](counts) == P["signs"](mode)[0]
                    blank.append(quiet)
                    for fire, (pay, closed, report), log in zip(
                        answers(front), trials, (strength, phase), strict=True
                    ):
                        own = bytes.fromhex(report)
                        witness = bytes.fromhex(closed)
                        assert own.startswith(
                            bytes.fromhex(word)
                        ) and witness.startswith(bytes.fromhex(before))
                        assert fire == bool(pay)
                        if fire:
                            assert pay[:4] == [h, v, own[14], slot]
                            assert chart[h][0][own[14]] == v and witness[13] == slot
                        # Only the order of these two arrivals may change.
                        assert quiet[12] < 3 and min(quiet[13:15]) >= 3
                        if quiet[13] != slot and fire:
                            assert quiet[14] == slot
                            assert (
                                witness == quiet[:13] + quiet[13:15][::-1] + quiet[15:]
                            )
                        else:
                            assert witness == quiet
                        log.append(witness)
                    hits.append((strength[-1][13] == slot, phase[-1][13] == slot))
                assert len(starts) == 1
                visible = blank[1][13] != slot
                assert visible == (flip == (level == 202))
                assert hits == (
                    [(True, False), (False, False), (True, True)]
                    if visible
                    else [(True, True)] * 3
                )
                leak = 0 if j != 6 else (39 if level == 202 else 23) - int(flip)
                for log in (blank, strength):
                    assert difference(log[0], log[2]) == leak
                assert difference(phase[0], phase[2]) == (14 if visible else leak)
                assert all(page[:13] == phase[0][:13] for page in strength + phase)
                print(level, rev, j, flip, "visible", visible, "strength leak", leak)
    assert next(rows, None) is None


if __name__ == "__main__":
    if sys.argv[1:] == ["--intake"] and __debug__:
        acquire(cuts=True)
    else:
        P["replay"]("phase_power.py", FILE, DIGEST, acquire, check)
