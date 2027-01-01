"""Extend four earlier preparations using the same registered Y and Z."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / 'intake_clock/clock.py'))
L, R = C["LAB"], C["R"]


def measure(*, stop=116, reference=C["Z"], target=C["Y"],
            masks=L["OFFSET"], priorities=(True, False), matched=True):
    lab = L["LAB"]
    sys.path.insert(0, str(lab["HERE"].parents[6]))
    sys.path.insert(0, str(lab["HERE"].parents[3]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration
    mirror = run_path(str(lab["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    decoder = R["PR"]["CIRCUIT"]["BOOK"]["READ"]["READ"]["decode"]
    for mask in masks:
        for descending in priorities:
            trials = []
            for reverse in (False, True):
                _, sites, keep, _, offsets = lab["panel"](202, 1, reverse)
                pairs, words = lab["capture"](mirror, registration, (202, 1, descending, 4, mask),
                                              reverse, (reference,), target=target, stop=stop)
                books = {}
                for x, raw in zip(keep, words, strict=True):
                    h = sites[x]
                    ops = bytes(op & 7 for op in bytes.fromhex(raw))
                    books[x] = tuple(decoder(h, offsets[h], descending, ops.hex()))
                counts = [sum(v >= 3 for v in w) for w in books.values()]
                print(mask, descending, reverse, min(counts), max(counts), flush=True)
                L["LEDGER"](books)
                trials.append(R["encode"](books, pairs[0][1]))
            if matched:
                assert trials[0] == trials[1]
            yield [mask, descending], trials[0] if matched else trials


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates only a missing file.")
    raw = json.dumps(list(measure()), separators=(",", ":")).encode()
    path = HERE / "trains.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
