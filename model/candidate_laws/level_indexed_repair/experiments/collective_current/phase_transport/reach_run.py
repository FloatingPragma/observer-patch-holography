"""Cross the sphere level with the extent of the prepared traffic."""

from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
pages = run_path(str(HERE / "pages_run.py"))
rings = pages["rings"]
probe = pages["probe"]
FILE = HERE / "reach.json.gz"


def trials():
    for level, radius in ((5, 15), (202, 15), (202, 26)):
        yield from product((level,), (radius,), range(3), (False, True), range(2), range(6))


def capture(template, design, reverse):
    from engine import Settlement

    level, radius, rot, desc, third, setting = design
    ready, index, _ = probe["prepare"](
        template, (level, rot, desc, setting), reverse, wide=radius == 26, radius_limit=radius,
        hands=rings["moving"]["HANDS"], counts=rings["moving"]["COUNTS"],
        changes=rings["CHANGES"], tilts=rings["tilts"](1))
    sources = pages["labels"](0) + (((3, 0), (4, 2))[third],)
    sites = [index[x] for x in sources]
    mask = ready.a.mask.copy()
    mask.fill(0)
    for k, u in enumerate(sites):
        mask[u] = 1 << k
    bank = Settlement(replace(ready.a, sources=sites, mask=mask))
    bank.advance(limit=14, reverse=reverse)
    assert not bank.settled
    early = [bank.words(index[x]).tobytes() for x in ((0, 1), (0, 0))]
    bank.advance(reverse=reverse)
    assert bank.settled
    for word, x in zip(early, ((0, 1), (0, 0)), strict=True):
        assert bank.words(index[x]).tobytes().startswith(word)
    panel = (*pages["READERS"], pages["WRITER"])
    return ([w.hex() for w in early], [pages["stamp"](bank, index[x]) for x in panel],
            [bank.words(index[x]).tobytes().hex() for x in panel], bank.fingerprint())


def replay():
    template = run_path(str(probe["lab"]["legacy"] / "mirror_run.py"))["template"]
    for design in trials():
        first = capture(template, design, False)
        second = capture(template, design, True)
        assert first[0] == second[0]
        if design[0] == 5:
            assert first == second
        yield design, first, second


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
