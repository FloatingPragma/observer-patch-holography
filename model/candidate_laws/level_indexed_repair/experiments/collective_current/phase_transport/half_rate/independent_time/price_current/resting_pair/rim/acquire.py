"""Opening 54, first mounting and ordinary priority. Change one grant at release."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
FILE = HERE / "runs.json.gz"


def acquire():
    base, nodes, units, shifts, _ = LAB["R"]["prepare"](202, False)
    enrolled = set(nodes.values())
    around = sorted(v for v, j in nodes.items() if set(base.a.near[j]) - enrolled)
    assert len(enrolled) == 166 and len(around) == 30
    original = decompress((HERE.parent / "second.json.gz").read_bytes())
    assert (
        sha256(original).hexdigest()
        == "e558a59e0975db2796c6967faeb39553ed676330d3a6a8834ff92adb7c301fec"
    )
    (ref,) = [
        arms
        for rev, flip, case, readers, arms in json.loads(original)
        if not rev and not flip and case == 54 and readers == sorted(nodes)
    ]
    rows = []
    for rim in around:
        readers, arms = LAB["experiment"](
            base, nodes, units, shifts, 54, False, False, 1, rim=rim
        )
        # Same flags, paid preparation and price measurements before release.
        # JSON normalization accounts for integer keys and tuple grants.
        assert readers == sorted(nodes)
        assert json.loads(json.dumps([arm[:3] for arm in arms])) == [a[:3] for a in ref]
        rows.append([rim, readers, [arm[3] for arm in arms]])
        print("Completed", rim, flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(FILE.read_bytes()) == data
    print(sha256(data).hexdigest())
