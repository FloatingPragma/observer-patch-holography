"""Directly register 54 at 79 and 79 at 110 on the same earlier grants."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "listener_native.py"))
TEST = run_path(str(HERE / "offsets.py"))
PULSE = TEST["PULSE"]


def register(names, readers, third):
    plans = {
        tag: ((46, 14, 1), (None, x, 1), (None, y, 1))
        for tag in names for x, y in [map(int, tag.split("-"))]
    }

    def get(reverse):
        return LAB["record"](reverse, False, readers, transfers=plans,
                             arms=tuple(PULSE["S"][arm] for arm in ("C" if third else "AB")))

    data = get(False)
    assert data == get(True)
    return data


def main():
    third = "--third" in sys.argv[1:]
    panels = dict(TEST["other"](third))
    tags = sorted({key.split("/")[2] for key in panels})
    assert (len(panels), len(tags)) == ((66, 66) if third else (126, 63))
    first = register(tags, (54, 79), third)
    last = register(tags, (110, 79), third)
    output = {}
    for key, (words, row) in panels.items():
        _, arm, tag = key.split("/")
        code = PULSE["S"][arm]
        a, b = first[code][tag], last[code][tag]
        one, two = a.pop("front"), b.pop("front")
        assert a == b
        ports = {int(u): r for u, r in row["roster"].items()}
        assert words == {int(u): PULSE["S"]["answer"](int(u), bytes.fromhex(t), ports)
                         for u, t in a["words"].items()}
        output[key] = [one["79"], two["110"]]
    raw = json.dumps(output, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("third.json.gz" if third else "offsets.json.gz")
    if "--record" in sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(len(output), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--third"], ["--third", "--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    main()
