"""Register 131 with 264 directly on the two-grant menu."""

from gzip import GzipFile, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
observe = run_path(str(HERE.parent / "acquire.py"))["observe"]


def main():
    base = json.loads(decompress((HERE.parent / "records.json.gz").read_bytes()))
    rows = observe((264, 131), False, False, True)
    assert rows == observe((264, 131), False, True, True)
    for arm in "ABC":
        assert rows.pop(arm) == base["opening"][arm]
    assert len(rows) == 198 and rows.keys() == base["stress"].keys()
    assert all(r[0] == base["stress"][k][0] for k, r in rows.items())
    payload = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "pair.json.gz"
    if sys.argv[1:] and not path.exists():
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
        ):
            z.write(payload)
    assert decompress(path.read_bytes()) == payload
    print("Two-way registration at 264 on 198 purchases", sha256(payload).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
