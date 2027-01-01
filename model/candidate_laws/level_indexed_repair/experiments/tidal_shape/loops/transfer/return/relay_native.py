"""Reverse the receipt priority at three readers on the two matched copies."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
ARM = A["S"]["A"]
P = (12, 27, 46)


def acquire():
    tests = {f"1-{u}-{v}": ((46, 14, 1), (u, v, 1)) for u, v in ((31, 50), (50, 31))}

    def run(reverse):
        return A["L"]["record"](
            reverse, False, readers=(46, 5), transfers=tests, arms=(ARM,), turn=P
        )[ARM]

    control = run(False)
    assert control == run(True)
    previous = json.loads(gzip.decompress((HERE / "returns.json.gz").read_bytes()))[ARM]
    result = {}
    for label, row in control.items():
        old = previous[label]
        assert old["extra"] == row["extra"] and old["loss"] == row["loss"]
        result[label] = {str(u): row["words"][str(u)] for u in P}
        assert row["words"] == {**old["words"], **result[label]}
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    encoded = acquire()
    path = HERE / "relay.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(path.read_bytes()) == encoded
    print("Both transfers agree in both service orders. Only the three readers change.")
