"""Transmit a fresh bit along both two-contact paths of each recoil shot."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
p = runpy.run_path(str(HERE.parent / "acquire.py"))
sphere, lab, U, F, doors, grant, issue = (
    p[k] for k in ("sphere", "lab", "U", "F", "DOORS", "funded", "issues")
)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def capture(width):
    reference = load(HERE.parent / "books.json.gz")
    reporters = load(HERE.parents[1] / "recurring_charge/books.json.gz")["reporters"]
    records = []
    for priority in (0, 1):
        bare, ids, _ = lab["apparatus"](width, priority, False, reporters)
        for j in range(3):
            start = reference[priority][f"2/{j}"]
            incident = doors[(j + 2) % 3]
            author = next(
                h
                for h in sphere.chart(incident)
                if h not in (U, *doors) and not sphere.drain(h // 2)
            )
            assert U not in sphere.chart(author)
            for mode in ("marked", "erased", "blocked"):
                stock = np.zeros_like(bare.a.stock)
                hand = np.zeros_like(bare.a.hand)
                mask = np.zeros_like(bare.a.mask)
                for d in doors:
                    stock[ids[d]] = 1
                    hand[ids[d]] = sphere.chart(d).index(U)
                hand[ids[author]] = sphere.chart(author).index(incident)
                mask[ids[author]] = int(mode != "erased")
                cold = sphere.Settlement(
                    replace(bare.a, stock=stock, hand=hand, mask=mask)
                ).advance()
                bank = grant(cold, ids, start["grants"])
                assert issue(bank, ids, [F] * (3 * (2 + j))) == start["source"]
                assert issue(bank, ids, [U] * j) == start["prep"]
                # The outside author pays the incident station in all three arms.
                shot = grant(bank, ids, [author, author])
                launch = issue(shot, ids, [author])
                hit = issue(shot, ids, [] if mode == "blocked" else [incident])
                exits = issue(shot, ids, [U] if mode == "blocked" else [U, U])
                assert lab["mounted"](shot, [ids[U]]) == 8
                records.append(
                    dict(
                        priority=priority,
                        j=j,
                        author=author,
                        incident=incident,
                        mode=mode,
                        launch=launch,
                        hit=hit,
                        exits=exits,
                    )
                )
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing receipt.")
    rows = capture(5)
    assert rows == capture(9)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "bit-books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Replayed 36 marked, erased and blocked shots on both physical collars.")
