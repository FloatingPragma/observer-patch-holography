"""Continue the public three-source apparatus without changing any original setting."""

import gzip
import json
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[4] / "openwave/charge/three_arm/acquire.py"))
P, PAY, DONORS = (BASE[k] for k in ("P", "PAY", "DONORS"))


def schedules():
    for pair in combinations_with_replacement(range(3), 2):
        a, b = map(str, pair)
        yield a + b, (a + b,)
        yield a + "/" + b, (a, b)
        if a != b:
            yield b + "/" + a, (b, a)
    for group in ("000", "111", "222", "0012", "0112", "0122"):
        yield group, (group,)


def acquire(width):
    output = {}
    for rev in (False, True):
        roster, runs = {}, {}
        for marks in (False, True):
            ready, ids, _, stops = BASE["opening"](width, rev, marks)
            for key, schedule in schedules():
                bank = ready
                stages = []
                for group in schedule:
                    bank, stage = BASE["OLD"]["measure"](
                        bank, ids, [DONORS[int(i)] for i in group], roster
                    )
                    stages.append(stage)
                assert bank.settled

                def bids(u):
                    ans = []
                    for n in range(3):
                        grants = {ids[u]: n}
                        b = P.reserve(bank, grants)
                        P.advance_reserved(b, grants, limit=0)
                        event = PAY(b, ids[u])
                        ans.append(
                            None
                            if event is None
                            else [int(event[0]), int(event[1]), *event[2:]]
                        )
                    return ans

                runs[f"{int(marks)}/{key}"] = dict(
                    stages=stages, bids={u: bids(u) for u in stops}
                )
        output[str(int(rev))] = dict(roster=roster, shots=runs)
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Two, three and four admissions reproduce on both collars and priorities.")
