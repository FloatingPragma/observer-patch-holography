"""Follow a paid contact twice on one continuing bank, funding only refusals."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ORIGIN = run_path(str(HERE.parent / "acquire.py"))
WORK, CORE, READER = (ORIGIN[key] for key in ("WORK", "CORE", "READER"))
SOURCE, CATCH = ORIGIN["SOURCE"], ORIGIN["CATCH"]


def equal_native(pair):
    original, substitute = pair
    for key in WORK["FIELDS"]:
        left, right = (getattr(bank, key) for bank in pair)
        if key == "stock":
            assert right[-1] == left[-1] + 1
            left, right = left[:-1], right[:-1]
        assert np.array_equal(left, right), key
    assert original.funding_log != substitute.funding_log
    assert original.remaining[SOURCE] == substitute.remaining[SOURCE] + 1


def controller(bank, ids):
    station = CATCH
    for stage in range(3):
        for _ in range(3):
            ticket = WORK["pay"](bank, station)
            yield [station, "bid", ticket]
            if ticket is not None:
                if stage == 0:
                    station = ids[ticket[1]]
                break
            CORE.advance_reserved(bank, [station], limit=0)
            yield [station, "fund", 1]
        else:
            raise AssertionError("Two grants should buy the next job")


def trial(parent, ids, vacant):
    pair = [deepcopy(parent), deepcopy(parent)]
    for bank in pair:
        if vacant:
            bank.stock[CATCH] -= 1
            bank.stock[-1] += 1
    substitute = pair[1]
    substitute.stock[SOURCE] -= 1
    substitute.stock[-1] += 1
    CORE.advance_reserved(substitute, [SOURCE], limit=0)
    assert parent.progress[1] == 0
    equal_native(pair)
    for bank in pair:
        bank.advance()
        assert bank.settled
        assert np.all(bank.stock[:-1] <= 1)
    equal_native(pair)
    rows = [[], []]
    for actions in zip(*(controller(bank, ids) for bank in pair), strict=True):
        assert actions[0] == actions[1]
        equal_native(pair)
        for record, action in zip(rows, actions, strict=True):
            record.append(action)
    return dict(zip(("retained", "substitute"), rows, strict=True))


def run():
    entry = READER["load"](READER["UN"] / "seeds202.json.gz")["1480"]
    op = WORK["prepare"](202, seed=1480)
    ids = {WORK["name"](op, u): u for u in range(op.sink)}
    grants = [SOURCE, CATCH, CATCH] + list(map(int, op.near[CATCH]))
    bank = CORE.reserve(WORK["Settlement"](op), grants)
    bank.advance(limit=entry["firstCut"])
    result = {}
    for i, ticket in enumerate(entry["lastWalk"]):
        u, v = (ids[name] for name in ticket[:2])
        if i in (247, 251):
            assert u == SOURCE and bank.credit[u] == {247: 769, 251: 771}[i]
            assert np.flatnonzero(bank.stock[:-1] > 1).tolist() == [SOURCE]
            for vacant in (0, 1):
                result[f"{i}/{vacant}"] = trial(bank, ids, vacant)
        if i == 251:
            break
        before = int(bank.debit[u])
        while bank.debit[u] == before:
            bank.advance(limit=1)
        assert ticket[2:] == [
            int(bank.words(u)[-1]),
            int(bank.words(v)[-1]),
            int(bank.debit[u]),
            int(bank.credit[v]),
        ]
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All eight adaptive enrollments replayed, including every field comparison.")
