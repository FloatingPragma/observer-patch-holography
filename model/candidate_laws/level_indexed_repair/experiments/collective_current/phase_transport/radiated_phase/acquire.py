"""Launch only the local funded pairs, then record the entire free settlement."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "layout.py"))
BASE = run_path(str(HERE.parent / "half_rate/acquire.py"))
WIDE = run_path(str(HERE / "wider.py"))["prepare"]
TABLE, CENTRE, PATHS, ARMS = (RIG[k] for k in ("TABLE", "CENTRE", "PATHS", "ARMS"))


def exposure(level, radius, reverse, delayed, phases, paths=PATHS):
    names, _, contacts = RIG["layout"](level, paths)
    if level == 202 and radius > 25:
        bank, coord, _ = WIDE(radius, reverse)
    else:
        bank, coord, _ = BASE["PROBE"]["prepare"](
            BASE["TEMPLATE"], (level, 0, False, 0), reverse, changes=(),
            hands=tuple(tuple(h for h, _ in lane) for lane in TABLE),
            counts=tuple(n for _, n in TABLE[0]), radius_limit=radius,
        )
    # The narrow control leaves some enrolled stations outside the striped
    # region. They still retain their actual physical books in the window.
    opening_index = {h: i for i, h in enumerate(bank.a.names)}
    stations = {p: 2 * opening_index[n // 2] + n % 2 for p, n in names.items()}
    source = stations[CENTRE]
    motor = stations[contacts(CENTRE)[1]]
    slot = list(bank.a.priority[source]).index(motor) + 3
    if delayed:
        for _ in range(16):
            if slot in bank.words(source):
                break
            bank.advance(limit=1, reverse=reverse)
        else:
            raise AssertionError("source clock did not register")
    before = {str(names[p]): len(bank.words(k)) for p, k in stations.items()}
    payments = []
    for phase in phases:
        route = paths[phase]
        for x, y in zip(route, route[1:]):
            t = BASE["PAY"](bank, coord[x])
            assert t and list(map(int, t[:2])) == [names[x], names[y]]
            payments.append(t)
    bank.advance(reverse=reverse)
    assert bank.settled
    return dict(
        early=payments, cut=before, total=int(bank.sent.sum()),
        books={str(names[p]): bank.words(k).tobytes().hex() for p, k in stations.items()},
    )


def main(wide, train):
    results = {}
    paths = RIG["LONG_TRAIN" if train == 4 else "TRAIN"] if train else PATHS
    designs = ((202, 44, False), (202, 44, True)) if wide or train else (
        (202, 25, False), (202, 25, True), (202, 15, False), (5, 15, False), (5, 15, True)
    )
    for level, radius, reverse in designs:
        for delayed in (0, 1):
            key = f"{level}/{radius}/{int(reverse)}/{delayed}"
            results[key] = {arm: exposure(level, radius, reverse, delayed, phases, paths)
                            for arm, phases in ARMS.items()}
            print(key, flush=True)
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("long_train.json.gz" if train == 4 else "train.json.gz" if train else "wider.json.gz" if wide else "books.json.gz")
    if sys.argv[1:] == ["--record"] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    train = 4 if "--long" in sys.argv else 2 if "--train" in sys.argv else 0
    if train:
        sys.argv.remove("--long" if train == 4 else "--train")
    wide = "--wide" in sys.argv
    if wide:
        sys.argv.remove("--wide")
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    assert not (wide and train)
    main(wide, train)
