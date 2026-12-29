"""Drive calibration from the actual catchers' invoices, then take one unknown shot."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "protocol.py"))
R = P["R"]
M = run_path(str(HERE.parent / "acquire.py"))
SHOT = run_path(str(HERE.parent / "single_shot" / "acquire.py"))


def acquire(width):
    lookup = R["decode_scan"]()
    routes = R["corrections"](P["TARGET"])
    confirm = P["check_confirmation"]()
    mesh, ids, _ = M["prior"]["LAB"]["apparatus"](width)
    archive = []
    for opening, mystery in P["enroll"]():
        bank, measure = M["make_meter"](mesh, ids, opening, 88, SHOT["rim_opening"]())
        panels = [measure(tuple(range(6)))]
        steps = [tuple(range(6))]

        def probe(sources):
            word = []
            for s in sources:
                steps.append((s,))
                panel = measure((s,))
                panels.append(panel)
                word.append(P["price_exit"](panel))
            return tuple(word)

        if opening in (531, 619):
            first = probe(P["DESCENDING"])
            assert probe(P["DESCENDING"]) == first
        signature = probe(R["SCAN"][:13])
        actions = routes[lookup[signature]]
        probe(actions)
        assert confirm[probe(P["CONFIRM"])] == P["TARGET"]
        shot = SHOT["take_shot"](bank, ids, mystery)
        archive.append(
            dict(
                opening=opening,
                pair=mystery,
                steps=steps,
                panels=panels,
                actions=actions,
                shot=shot,
            )
        )
    return archive


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "All 44 continuous calibrations and single shots agree on collars four and six."
    )
