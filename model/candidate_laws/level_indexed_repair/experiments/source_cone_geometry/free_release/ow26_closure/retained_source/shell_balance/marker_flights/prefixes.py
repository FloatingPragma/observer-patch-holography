from pathlib import Path
from runpy import run_path
from hashlib import sha256
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
RUN = run_path(str(HERE / "acquire.py"))["take"]


def load(name):
    return json.loads(gzip.decompress((HERE.parent / name).read_bytes()))


def collect(width):
    rows = {}
    for f, raw, marks in (
        ("forecast.json.gz", "address.json.gz", [0, 9, 12, 18, 23]),
        ("crossing-forecast.json.gz", "crossing.json.gz", [17, 18]),
    ):
        caller, count = load(f)["selected"][0]
        assert max(marks) == count
        spec = dict(caller=caller, marks=marks, archive=load(raw))
        rows[str(caller)] = dict(
            marks=marks, bank=RUN(width, load("books.json.gz"), spec)
        )
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    assert (
        sha256((HERE / "PREFIXES.md").read_bytes()).hexdigest()
        == "f4cd00e583614cd31a570d5e0e89f03abae5038ffd71a830a326d94fe147f5f3"
    )
    data = collect(14)
    assert data == collect(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "prefixes.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "Verified 7 enrolled cuts in the two original programmes, in all four preparations and both collars."
    )
