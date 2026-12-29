"""Look for the registered clock in settlements without hand alignment."""

from collections import Counter
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import prepare, Settlement  # noqa: E402

TABLE = bytes(49 if w % 8 < 3 else 48 for w in range(256))
PATTERNS = [
    re.compile(rb"(?=(?<!1)(" + b"".join(b"1" * int(n) + b"0+" for n in cycle) + rb")1)")
    for cycle in ("312", "123", "231", "321", "213", "132")
]


def longest(words):
    """Require the next issue after the three receipt gaps to be present."""
    stream = words.translate(TABLE)
    best = [0, 0]
    for k, pattern in enumerate(PATTERNS):
        run = {}
        for match in pattern.finditer(stream):
            i, j = match.span(1)
            if j - i == 12:
                run[i] = 1 + run.get(i - 12, 0)
                best[k // 3] = max(best[k // 3], run[i])
    return best


def neighbours(a, sites):
    """Screen all simple six-cycles, even if a different interpretation fits."""
    hits = set()

    def extend(path):
        start, u = path[0], path[-1]
        if len(path) == 6:
            if start in a.near[u] and path[1] < u:
                hits.add(tuple(path))
            return
        for v in a.near[u].tolist():
            if v > start and v in sites and v not in path:
                extend(path + [v])

    for u in sites:
        extend([u])
    return sorted(map(list, hits))


def survey(level, mixed):
    a = prepare(level, seed=1477)
    if mixed:
        a.stock[::2] = 3 * a.active[::2]
        a.stock[1::2] = a.active[1::2]
    first = Settlement(a).advance()
    other = Settlement(a).advance(reverse=True)
    assert first.settled and other.settled
    assert first.fingerprint() == other.fingerprint()
    measured = {u: longest(first.words(u).tobytes()) for u in range(a.sink) if a.active[u]}
    signs = []
    for side in range(2):
        peak = max(v[side] for v in measured.values())
        station = next(u for u, v in measured.items() if v[side] == peak)
        candidates = sorted(u for u, v in measured.items() if v[side] >= 8)
        signs.append(dict(
            peak=peak, example=station, address=a.address(station),
            distribution=sorted([k, n] for k, n in Counter(
                v[side] for v in measured.values()
            ).items()),
            candidates=candidates, rings=neighbours(a, set(candidates)),
        ))
    print(level, mixed, len(measured), [(s["peak"], len(s["candidates"]),
                                         len(s["rings"])) for s in signs], flush=True)
    return dict(level=level, mixed=mixed, count=len(measured), signs=signs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = [survey(lvl, mixed) for lvl in (3, 4, 202) for mixed in (False, True)]
    file = HERE / "survey.json"
    if sys.argv[1:] == ["--write"]:
        file.write_text("[\n" + ",\n".join(map(json.dumps, rows)) + "\n]\n", encoding="utf-8")
    else:
        assert rows == json.loads(file.read_text(encoding="utf-8"))
