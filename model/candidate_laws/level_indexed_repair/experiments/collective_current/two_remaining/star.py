"""Predict the first additional issue beyond the origin from four unfunded books."""

import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
FILE = HERE / "star.json.gz"
rule = run_path(str(HERE / "short.py"))
CASES = [(level, seed) for level in (1, 2, 202) for seed in range(7481, 7503)]


def blocks(raw):
    return [bytes(q) for _, q in groupby(bytes.fromhex(raw), key=lambda x: (x & 7) < 3)]


def predict(near, past, ordinary):
    books = {h: blocks(w) for h, w in ordinary.items()}
    sides = {h: rule["registers"](w)[1] for h, w in past.items()}
    track = []
    for j in range(256):
        if any(len(w) <= 2 * j + 1 for w in books.values()):
            return track, "end"
        paid = books[0][2 * j]
        if len(paid) > 3 or (j == 0 and len(paid) != 2):
            return track, "dispatch"
        dest = []
        for word in paid:
            if word & 7 != sides[0]:
                return track, "order"
            dest.append(near[0][word & 7])
            sides[0] = (sides[0] + 1) % 3
        h = near[0][sides[0]]
        for v in near[0]:
            received, issues = books[v][2 * j:2 * j + 2]
            # In ordinary priority 0 is first at each neighbour.
            if (received[0] & 7 == 3) != (v in dest) or len(issues) > 3:
                return track, "alignment"
            for word in issues:
                if word & 7 != sides[v]:
                    return track, "order"
                sides[v] = (sides[v] + 1) % 3
        track.append(h)
        if len(books[h][2 * j + 1]) < 3:
            return track, near[h][sides[h]]
    return track, "limit"


def acquire(level, seed, reverse):
    from continuation import reserve, advance_reserved

    bank = rule["trigger"](level, seed, reverse)
    if bank is None:
        return {"miss": "no trigger"}
    a = bank.a
    group = [0] + list(map(int, a.near[0]))
    if a.sink in group or len(set(group)) != 4:
        bank.advance(reverse=reverse)
        assert bank.settled
        return {"miss": "boundary"}
    near = {h: [int(v) if v != a.sink else -1 for v in a.near[h]] for h in group}
    past = {h: bank.words(h).tobytes().hex() for h in group}
    if len(blocks(past[0])[-1]) != 2:
        bank.advance(reverse=reverse)
        assert bank.settled
        return {"miss": "width"}
    control = reserve(bank, [])
    funded = reserve(bank, [0])
    bank.advance(reverse=reverse)
    assert bank.settled
    ordinary = {h: bank.words(h)[len(past[h]) // 2:].tobytes().hex() for h in group}
    plan = predict(near, past, ordinary)
    track, exit_site = plan
    # Funding is admitted only after the estimate has been made.
    advance_reserved(funded, [0], limit=0)
    prefix = {}
    frames = []
    if isinstance(exit_site, int):
        for h in group:
            prefix[h] = b"".join(blocks(ordinary[h])[:2 * len(track)]).hex()
        for run in (control, funded):
            steps = []
            for index in range(2 * len(track)):
                homes = group.copy()
                if index == 2 * len(track) - 1 and exit_site >= 0 and exit_site not in homes:
                    homes.append(exit_site)
                start = {h: len(run.words(h)) for h in homes}
                run.advance(limit=1, reverse=reverse)
                steps.append({str(h): run.words(h)[start[h]:].tobytes().hex() for h in homes})
            frames.append(steps)
    else:
        prefix = ordinary
    for run in (control, funded):
        run.advance(reverse=reverse)
        assert run.settled
    assert control.fingerprint() == bank.fingerprint()
    priority = []
    if isinstance(exit_site, int) and exit_site >= 0:
        priority = [int(h) for h in a.priority[exit_site] if h >= 0]
    return dict(near=near, past=past, ordinary=prefix, plan=plan, frames=frames,
                priority=priority, fingerprints=[run.fingerprint() for run in (control, funded)])


def run():
    data = {}
    for level, seed in CASES:
        case = f"{level}/{seed}"
        row = acquire(level, seed, False)
        assert row == acquire(level, seed, True)
        data[case] = row
        if "miss" in row:
            print(case, row["miss"])
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Run without options for full replay.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = json.dumps(run(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
