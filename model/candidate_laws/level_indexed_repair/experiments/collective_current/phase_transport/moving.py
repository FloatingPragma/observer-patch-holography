"""Two local reports predict the next joint reading and both entering payments."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
run = run_path(str(HERE / "moving_run.py"))
routes = run_path(str(HERE / "routes.py"))
read = routes["calc"]["read"]
verify = run_path(str(HERE / "probe.py"))["check_paths"]
DIGEST = "0bbc452d30d80dba5bcc4c4a460d5088436abad2718ef889229c70412c0e81e6"
TABLE = (tuple(zip(run["HANDS"][0], run["COUNTS"], strict=True)),
         tuple(zip(run["HANDS"][1], (1, 1, 2, 2, 1, 2), strict=True)))


def signal(book, group=1):
    return list(read["groups"](book))[group - 1]


def prediction(launch, intervention):
    """Report multiplicities from the first intake at two different stations."""
    code = {"12": 0, "1": 1, "2": 1, "0": 2}[signal(launch)]
    hit = {"01": 3, "012": 1, "0": 2}[signal(intervention)]
    return tuple(code - int(code == 2 and hit <= k) for k in (1, 2))


def incoming(books, j):
    """Independent readings from the two payers and the receiver."""
    position = 3 * (j - 1)
    first, second = books[position, 1], books[position - 1, -1]
    receiver = books[position, 0]
    group = 4 * j
    a = {"12": False, "012": True}[signal(first, group)]
    b = {"2": False, "02": True}[signal(second, group)]
    assert not b or a
    blocks = list(read["groups"](receiver))
    assert 1 + sum(map(len, blocks[:group - 1])) == 6 * j
    assert blocks[group - 1] == "0" + "1" * a + "2" * b
    # Match the actual extra payments by directed ordinal on each arm.
    for side, word, extra in ((1, first, a), (2, second, b)):
        if extra:
            ticket = sum(side == int(z) for g in blocks[:group] for z in g)
            assert ticket == 2 * j + 1
            assert word.count(side) >= ticket
    return int(a) + int(b)


def advance(p, t):
    result = Counter()
    for x, k in p.items():
        assert abs(k) <= 2
        sign = 1 if k > 0 else -1
        for j in range(abs(k)):
            result[routes["walk"](TABLE, sign, t, x, bool(j))] += sign
    return {x: n for x, n in result.items() if n}


def route(setting, stop):
    initial = [Counter() for _ in range(3)]
    for i, (r, y, x, s) in enumerate(run["CHANGES"]):
        if setting & (1 << i):
            for row, loc in zip(initial, (r, y, x), strict=True):
                row[loc] += s
    frames = [dict(initial[0])]
    for t in range(-2, stop - 1):
        frames.append(advance(frames[-1], t))
        if t < 0:
            assert frames[-1] == initial[t + 3]
    return frames


def certificate():
    assert routes["deliver"](TABLE[0], 0) == tuple(n for _, n in TABLE[1])
    assert routes["deliver"](TABLE[1], 1) == tuple(3 - n for _, n in TABLE[0])
    frames = route(3, 10)
    for k in range(3):
        assert {read["add"](x, (3, 0)): n for x, n in frames[k].items()} == frames[k + 8]
    assert all(len(p) == 2 for p in frames[3:10])
    return frames


def audit():
    raw = gzip.decompress(run["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    stats = Counter()
    for (design, inner, outer, records), promised in zip(json.loads(raw), run["trials"](), strict=True):
        assert tuple(design) == promised
        level, rot, desc, setting = design
        if level == 5:
            assert inner == outer
        radius, stop = run["limits"](level)
        _, _, offset = run["lab"]["chart"](level, rot)
        panel = run["probe"]["rim"](level, rot, radius)
        books = {}
        for (x, u), w in zip(panel.items(), records, strict=True):
            books[x] = tuple(read["decode"](u // 2, offset[u // 2], desc, w))
        forecast = prediction(books[-3, 0], books[-1, -4])
        assert signal(books[-3, 0]) == ("12", "1", "2", "0")[setting % 4]
        assert signal(books[-1, -4]) == ("01", "012", "0")[setting // 4]
        for j in range(1, 2 if level == 5 else 3):
            result = incoming(books, j)
            assert result == forecast[j - 1]
            stats[j, result] += 1
        verify(design, books, stop, TABLE, route(setting, stop))
        stats["books"] += len(books)
        stats["openings"] += 1
    return stats


if __name__ == "__main__":
    print(certificate())
    print(audit())
