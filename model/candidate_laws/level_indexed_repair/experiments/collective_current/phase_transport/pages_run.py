"""Record the paid causal past of three readers and their settled pair pages."""

from collections import defaultdict
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
rings = run_path(str(HERE / "rings_run.py"))
probe = rings["probe"]
FILE = HERE / "pages.json.gz"
READERS = ((0, 1), (0, 3), (0, 0))
WRITER = (-3, 1)


def labels(choice):
    return ((-12, -9), (-14, -7)) + ((), ((3, 0),), ((-6, 9),))[choice]


def trials():
    yield from product(range(3), (False, True), (1, 3), range(3), range(6))


def stamp(bank, u):
    code = int(bank.page[u, 0])
    if not code:
        return None
    credit, v = divmod(code, 1 << 32)
    return 2 * bank.a.names[(v - 1) // 2] + (v - 1) % 2, credit


def capture(template, design, reverse):
    from engine import Settlement

    rotation, desc, bits, ink, launch = design
    chart, xy, _ = probe["lab"]["chart"](202, rotation, True)
    ready, index, size = probe["prepare"](
        template, (202, rotation, desc, launch), reverse, wide=True,
        hands=rings["moving"]["HANDS"], counts=rings["moving"]["COUNTS"],
        changes=rings["CHANGES"], tilts=rings["tilts"](bits))
    assert size == 26 and not ready.a.mask.any()
    sites = [index[x] for x in labels(ink)]
    mask = ready.a.mask.copy()
    for k, u in enumerate(sites):
        assert u % 2 == 0
        mask[u] = 1 << k
    bank = Settlement(replace(ready.a, sources=sites, mask=mask))
    keep = defaultdict(list)
    for h, z in xy.items():
        keep[size + 1 - chart.distance[h]].append(z)
    words = {}
    for step in range(1, size + 2):
        bank.advance(limit=1, reverse=reverse)
        assert not bank.settled
        if step == 11:
            active = sha256()
            for column in (bank.hand, bank.stock, bank.mask):
                active.update(column.tobytes())
            before = bank.sent.copy()
        for x in keep[step]:
            words[x] = bank.words(index[x]).tobytes()
    bank.advance(reverse=reverse)
    assert bank.settled
    for x, word in words.items():
        assert bank.words(index[x]).tobytes().startswith(word)
    terminal = [[sha256(bank.words(index[x]).tobytes()).hexdigest(), stamp(bank, index[x])]
                for x in (*READERS, WRITER)]
    lab = [active.hexdigest(), sha256((bank.sent - before).tobytes()).hexdigest()]
    return [words[x].hex() for x in sorted(words)], terminal, lab, bank.fingerprint()


def replay():
    template = run_path(str(probe["lab"]["legacy"] / "mirror_run.py"))["template"]
    for design in trials():
        words, terminal, lab, inner = capture(template, design, False)
        other, final, check, outer = capture(template, design, True)
        assert words == other
        assert [p for _, p in terminal] == [p for _, p in final]
        yield (design, inner, outer, words, terminal,
               [h for h, _ in final], lab, check)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = json.dumps(list(replay()), separators=(",", ":")).encode()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
