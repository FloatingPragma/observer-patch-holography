"""Vary five grants and receiving priority at the third observer."""

from gzip import GzipFile, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SET = run_path(str(HERE.parent / "acquire.py"))
SUBSETS = ({12, 27, 44}, {0, 46, 50}, {14, 50, 71})


def main():
    grants = {
        "-".join(map(str, s)): ((46, 14, 1), *((None, u, 1) for u in s))
        for s in combinations(SET["BUYERS"], 5)
        if any(a <= set(s) for a in SUBSETS)
    }
    assert len(grants) == 107
    rows = {}
    for tag in "ABC":
        arm = SET["SOURCE"][tag]
        for priority in (0, 1):
            for reverse in (False, True):
                records = SET["NATIVE"]["record"](
                    reverse,
                    False,
                    readers=(264, 131),
                    arms=(arm,),
                    transfers=grants,
                    turn=(264,) if priority else (),
                )[arm]
                for suffix, entry in records.items():
                    key = tag + "/" + suffix
                    if not priority:
                        assert rows.setdefault(key, entry) == entry
                    else:
                        base = rows[key]
                        assert (
                            entry["extra"] == base["extra"]
                            and entry["loss"] == base["loss"]
                        )
                        assert all(
                            s == base["words"][u]
                            for u, s in entry["words"].items()
                            if u != "264"
                        )
                        assert entry["words"].keys() == base["words"].keys()
                        assert base.setdefault(
                            "turn", [entry["words"]["264"], entry["front"]]
                        ) == [entry["words"]["264"], entry["front"]]
            print(tag, priority, len(rows), flush=True)
    payload = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "change.json.gz"
    if sys.argv[1:] and not path.exists():
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
        ):
            z.write(payload)
    assert decompress(path.read_bytes()) == payload
    print(len(rows), sha256(payload).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
