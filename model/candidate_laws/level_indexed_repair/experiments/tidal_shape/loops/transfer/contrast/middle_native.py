"""Listen at 233, once with 50 and once with 186."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "clocks.py"))
collect = run_path(str(HERE / "clock_native.py"))["collect"]


def main():
    _, pairs, _ = LAB["archive"]()
    data = {tag: [] for tag in pairs}
    for source in (50, 186):
        for tag, row in collect(pairs, (source, 233)).items():
            data[tag].append(row.pop("front")["233"])
            assert row == {k: v for k, v in pairs[tag].items() if k != "traces"}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "middle.json.gz"
    if "--record" in sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(len(data), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    main()
