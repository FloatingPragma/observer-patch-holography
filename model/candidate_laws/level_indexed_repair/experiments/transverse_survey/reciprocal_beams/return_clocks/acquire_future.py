"""Close the prediction before running any joint release. Verify ordinary traversal."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import acquire_whole as whole  # noqa: E402
from before import CALIBRATE, programme, project  # noqa: E402


def survey(level, reverse):
    a = whole.prepare(level, seed=1515, stock=4)
    line, outer = next(whole.paths(a))
    ready = whole.Settlement(a).advance(reverse=reverse)
    assert ready.settled and (ready.stock[a.active] == 1).all()
    training = [outer[i % 5] for i in range(CALIBRATE)]
    batches = programme(outer)
    bank = whole.reserve(ready, training + [h for batch in batches for h in batch])
    start = {h: len(bank.words(h)) for h in outer}
    cuts = []
    for h in training:
        whole.advance_reserved(bank, [h], reverse=reverse)
        assert bank.settled and (bank.stock[a.active] == 1).all()
        cuts.append([len(bank.words(i)) - start[i] for i in outer])

    before = dict(
        line=line, outer=outer, sink=int(a.sink), cuts=cuts,
        ports={str(h): dict(near=bank.near[h].tolist(), priority=bank.priority[h].tolist())
               for h in line + outer},
        words={str(h): bank.words(h)[start[h]:].tobytes().hex() for h in outer},
    )
    reports = {}

    def last(h):
        assert h not in line
        if str(h) not in reports:
            op = next(int(w) & 7 for w in reversed(bank.words(h)) if (w & 7) < 3)
            reports[str(h)] = [bank.near[h].tolist(), op]
        return reports[str(h)]

    sealed = project(before, last)
    project(before, last, wrong=True)
    observed = []
    homes = line + [0]
    slot = 3 + bank.priority[0].tolist().index(line[0])
    for batch in batches:
        cut = {h: len(bank.words(h)) for h in homes}
        whole.advance_reserved(bank, batch, reverse=reverse)
        assert bank.settled and (bank.stock[a.active] == 1).all()
        counts = [sum((int(w) & 7) >= 3 for w in bank.words(h)[cut[h]:]) for h in line]
        counts.append(sum((int(w) & 7) == slot for w in bank.words(0)[cut[0]:]))
        observed.append(counts)
    return dict(before=before, reports=reports, sealed=sealed, observed=observed,
                lastTape=sha256(bank.tape.tobytes()).hexdigest())


def run():
    data = {}
    for level in (0, 1, 2, 3, 4, 202):
        row = survey(level, False)
        assert survey(level, True) == row
        data[str(level)] = row
        print(level, len(row["sealed"]), len(row["reports"]), flush=True)
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "prior-books.json.gz"
    if args.record:
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
