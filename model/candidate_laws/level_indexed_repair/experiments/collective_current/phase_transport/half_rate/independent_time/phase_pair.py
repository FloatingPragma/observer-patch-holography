"""A freely delivered comparison of three relative phases."""

from gzip import decompress, compress
from functools import cache
from collections import Counter
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "design.py"))
BASE = "c5279f4184a92c4bac3397010eb61f1c4e86ed213d2d2867d01efbea1432ed29"
FILE = HERE / "phase_pair.json.gz"
PANELS = ((5, False), (202, False), (202, True))
CASES = ["".join(x) for x in product("-fo", repeat=3)]


def readers(rings):
    left, middle, right = rings
    return {
        "LM": (left[0], middle[3]),
        "RM": (right[4], middle[3]),
        "LR": (left[0], right[3]),
    }


def source():
    data = decompress((HERE / "transfer.json.gz").read_bytes())
    assert sha256(data).hexdigest() == BASE
    return json.loads(data)


@cache
def passive(w, flip):
    # Reverse passive intakes only. The launch payments are individual.
    page = bytes.fromhex(w).translate(STRIP)
    if not flip:
        return page
    result = bytearray()
    for inc, ops in groupby(page, lambda q: q >= 3):
        if inc:
            result.extend(8 - q for q in reversed(list(ops)))
        else:
            result.extend(ops)
    return bytes(result)


STRIP = bytes(x % 8 for x in range(256))
DIGEST = "8ef951c81b881f1a402221f995e652445a303c20235b50c2c4c357da8bd21230"


def load():
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def books(group, phase, flip):
    actions, diff, _ = group[phase]
    pages = {int(k): bytearray() for k in group["---"][1]}
    for u, v, a, b, *_ in actions:
        pages[u].append(a)
        pages[v].append(8 - b if flip else b)
    for k, w in (group["---"][1] | diff).items():
        pages[int(k)].extend(passive(w, flip))
    assert len(pages) == 166
    return {k: bytes(w) for k, w in pages.items()}


def checksum(pages):
    h = sha256()
    for u, page in sorted(pages.items()):
        h.update(f"{u}/{len(page)}/".encode())
        h.update(page)
    return h.hexdigest()


def acquire():
    runner = run_path(str(HERE / "acquire.py"))
    mount = run_path(str(HERE.parents[4] / "openRSI/commands/mark_native.py"))["mount"]
    from copy import deepcopy

    pay = runner["SP"]["ACQ"]["PAY"]
    refs = source()
    table = list(LAB["designs"](6))[2]
    rows = []
    for level, rev in PANELS:
        _, _, rings, chart, sites = LAB["layout"](level)
        base, nodes, _ = runner["prepare"](
            level, rev, chart, sites, rings, "---", table
        )
        group = refs[f"{level}/{int(rev)}"]
        for flip in (False, True):
            priority = base.a.priority[:, ::-1].copy() if flip else base.a.priority
            for pair, (a, b) in readers(rings).items():
                # The existing reader mount uses slots four and one respectively.
                op, at = mount(base.a, nodes, (b, b, a, b, a), priority)
                first = type(base)(op)
                for setting in CASES:
                    bank = deepcopy(first)
                    for u, v in LAB["LAB"]["opening"](rings, setting):
                        ticket = pay(bank, at[u])
                        assert ticket and tuple(map(int, ticket[:2])) == (u, v)
                    bank.advance(reverse=rev)
                    assert bank.settled
                    pages = {u: bank.words(i).tobytes() for u, i in at.items()}
                    target = books(group, setting, flip)
                    assert pages == target, (
                        level,
                        rev,
                        flip,
                        pair,
                        setting,
                        [k for k in pages if pages[k] != target[k]][:4],
                    )
                    data = [
                        bank.front[i, : int(bank.credit[at[u]])].tolist()
                        for i, u in enumerate((a, b))
                    ]
                    rows.append(
                        [level, rev, flip, pair, setting, checksum(pages), *data]
                    )
                print(level, rev, flip, pair, len(rows), flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


def closes(page, front):
    n = 0
    m = []
    for inc, ops in groupby(page, lambda q: q >= 3):
        if inc:
            n += len(list(ops))
            value = front[n - 1]
        elif n:
            m.append(value)
    assert n == len(front)
    return m


ARMED = tuple(s for s in CASES if "-" not in s)
START = {"LM": 5, "RM": 4, "LR": 7}


def work(page):
    # Count issues in successive service groups. Skip the initial dispatch.
    counts = []
    sizes = None
    for incoming, ops in groupby(page, lambda q: q >= 3):
        if incoming:
            sizes = len(list(ops))
        elif sizes is not None:
            n = len(list(ops))
            assert n == sizes
            counts.append(n)
            if len(counts) == 8:
                break
    assert len(counts) == 8
    return tuple(counts)


def classify(w):
    return {(1, 1, 2, 2) * 2: 1, (2, 2, 1, 1) * 2: -1, (2, 1, 2, 1) * 2: 0}.get(w)


def phase(w, rings):
    return tuple(classify(work(w[r[0]])) for r in rings)


def leaps(m, pair, start=None):
    i = (start or START[pair]) - 1
    return tuple(b - a for a, b in zip(m[i::2], m[i + 2 :: 2]))


def predict(triple):
    left, m, r = triple
    return {"LM": 2 + 2 * left * m, "RM": 3 - m * r, "LR": 3 + 2 * left * r - m * r}


def free_pages(pages, rings, s):
    # Launch lengths are part of the protocol. Do not use their signs to decode the phase.
    cut = Counter()
    for u, v in LAB["LAB"]["opening"](rings, s):
        cut.update((u, v))
    result = {u: w[cut[u] :] for u, w in pages.items()}
    return result


def signs(s):
    return tuple({"f": 1, "o": -1, "-": 0}[x] for x in s)


def front_ok(w, z):
    assert len(z) == sum(q >= 3 for q in w) and z == sorted(z)
    return closes(w, z)


def prefix(page, front, k):
    # Local book through the issue closing intake k, and all marks received by then.
    n = i = 0
    for inc, ops in groupby(page, lambda q: q >= 3):
        count = len(list(ops))
        if inc:
            n += count
        elif n:
            k -= 1
            if k == 0:
                return page[: i + 1], front[:n]
        i += count
    raise AssertionError("missing issue")


def check():
    raw = iter(load())
    refs = source()
    timing = run_path(str(HERE / "transfer.py"))
    for level, rev in PANELS:
        loop, rd, rings, chart, _ = LAB["layout"](level)
        t = refs[f"{level}/{int(rev)}"]
        n = 9 if level == 202 else 5
        target = [(q, u) for u, _, p, s in rd for q in (p, s)]
        for flip in (False, True):
            # Reconstruct the 166 paid pages once per launch, including the launch itself.
            pages = {s: books(t, s, flip) for s in CASES}
            stock = {s: checksum(w) for s, w in pages.items()}
            for s, w in pages.items():
                f = free_pages(w, rings, s)
                assert phase(f, rings) == signs(s)
                if flip:
                    continue
                if s == "---":
                    path = timing["routes"](chart, f, rings, loop, target, n)
                    ref, _ = timing["measure"](path, chart, f, rings, n)
                trace, _ = timing["measure"](path, chart, f, rings, n)
                assert trace == ref
            if level == 202:
                for i, ring in enumerate(rings):
                    assert (
                        len({(s[i], tuple(pages[s][u] for u in ring)) for s in ARMED})
                        == 2
                    )
            history = {}
            for pair, (u, v) in readers(rings).items():
                for s in CASES:
                    lev, r, f, p, key, h, first, last = next(raw)
                    assert (lev, r, f, p, key, h) == (
                        level,
                        rev,
                        flip,
                        pair,
                        s,
                        stock[s],
                    )
                    front_ok(pages[s][u], first)
                    page = pages[s][v]
                    seq = front_ok(page, last)
                    history[pair, s] = (page, last)
                    d = leaps(seq, pair)
                    if pair == "LM":
                        matrix = ((3, 2, 2), (6, 4, 0), (0, 0, 4))
                        assert d[0] == matrix["-fo".index(s[0])]["-fo".index(s[1])]
                    if pair == "LR" and s[0] != "-" and s[2] != "-":
                        early = leaps(seq, pair, 5)[0]
                        assert ((early == 0) == (s[0] == s[2])) == (s != "fff")
                    if s not in ARMED:
                        continue
                    q = predict(signs(s))[pair]
                    if pair == "LR":
                        assert (d[0] > 3) == (s[0] == s[2])
                        assert d[:2] == (4 if s == "ofo" else q, 6 - q)
                        assert d[2] == q
                    else:
                        span = ({5: 3, 202: 8} if pair == "LM" else {5: 5, 202: 13})[
                            level
                        ]
                        assert d[:span] == tuple(
                            q if k % 2 == 0 else 6 - q for k in range(span)
                        )
            for m, r in product("fo", repeat=2):
                assert history["RM", "f" + m + r] == history["RM", "o" + m + r]
                left, right = (history["LM", m + r + x] for x in "fo")
                assert prefix(*left, 9) == prefix(*right, 9)
                assert (left == right) == (level == 202)
            print(level, rev, flip, "81 releases, full first record unchanged")
            passive.cache_clear()
    assert next(raw, None) is None


def replay(reader, file, digest, acquisition, verify):
    if not __debug__:
        raise SystemExit("Enable assertions")
    if sys.argv[1:] == ["--native"]:
        raw = acquisition()
        assert sha256(raw).hexdigest() == digest
        if file.exists():
            assert decompress(file.read_bytes()) == raw
        else:
            with file.open("xb") as stream:
                stream.write(compress(raw, mtime=0))
    elif sys.argv[1:]:
        raise SystemExit(f"usage: {reader} [--native]")
    verify()


if __name__ == "__main__":
    replay("phase_pair.py", FILE, DIGEST, acquire, check)
