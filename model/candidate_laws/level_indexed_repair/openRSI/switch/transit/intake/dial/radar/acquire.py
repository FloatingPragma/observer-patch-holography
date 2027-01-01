"""Register 170 with 131 and 135 separately and replay both traversals."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SET = run_path(str(HERE.parent / "returns/peer/acquire.py"))


def acquire(size, peer):
    if size == 2:
        observe = SET["observe"]
        x = observe((170, peer), False, False, True)
        assert x == observe((170, peer), False, True, True)
        earlier = json.loads(
            decompress((HERE.parent / "returns/peer/records.json.gz").read_bytes())
        )
        for name in "ABC":
            assert x.pop(name) == earlier["opening"][name]
        assert x.keys() == earlier["stress"].keys()
        assert all(a[0] == earlier["stress"][k][0] for k, a in x.items())
        return x
    names = ("stress", "four")
    previous = json.loads(
        decompress(
            (HERE.parents[1] / "pulse" / (names[size - 3] + ".json.gz")).read_bytes()
        )
    )["digests"]
    grants = {
        "-".join(map(str, extra)): ((46, 14, 1), *((None, u, 1) for u in extra))
        for extra in combinations(SET["BUYERS"], size)
    }
    rows = {}
    for tag in "ABC":
        arm = SET["SOURCE"][tag]
        for reverse in (False, True):
            batch = SET["NATIVE"]["record"](
                reverse, False, readers=(170, peer), arms=(arm,), transfers=grants
            )[arm]
            for suffix, entry in batch.items():
                key = tag + "/" + suffix
                marks = entry.pop("front")
                digest = sha256(json.dumps(entry, sort_keys=True).encode()).hexdigest()
                assert previous[key] == digest
                assert rows.setdefault(key, marks) == marks
        print(size, tag, len(rows), flush=True)
    assert rows.keys() == previous.keys()
    return rows


def save(size, peer):
    payload = json.dumps(
        acquire(size, peer), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / (f"pilot{size}.json.gz" if peer == 131 else f"third{size}.json.gz")
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(payload, mtime=0))
    assert decompress(path.read_bytes()) == payload
    print(size, len(payload), sha256(payload).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates missing archives.")
    for n in (2, 3, 4):
        save(n, 135)
        if n > 2:
            save(n, 131)
