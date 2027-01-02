"""Native acquisitions for the minimum dose and the additional placement at 36."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
B = run_path(str(HERE / "acquire.py"))
A = B["A"]
LAB = B["LAB"]


def discharge(lab, x, dose, reverse):
    grants = dict.fromkeys(sorted(R["RING"] | {x}), dose)
    child = LAB["reserve"](lab, grants)
    LAB["advance_reserved"](child, grants, reverse=reverse)
    assert child.settled and not child.remaining
    assert all(child.stock[:38] == 1)
    assert child.stock[child.a.sink] - lab.stock[lab.a.sink] == 9 * dose
    return A["since"](child, A["cut"](lab))


def capture():
    records = []
    for priority, cold, _ in R["archive"]():
        lab = LAB["Settlement"](
            LAB["prepare"](
                0, placement=1, seed=1744, stock=4, reverse_priority=priority
            )
        ).advance()
        assert lab.settled and A["since"](lab, [0] * 38) == cold
        rows = []
        for x in (35, 31):
            for dose in range(1 if x == 35 else 88, 90):
                pages = discharge(lab, x, dose, False)
                assert pages == discharge(lab, x, dose, True)
                rows.append([x, dose, pages])
        at36 = B["trial"](lab, 36, False)
        assert at36 == B["trial"](lab, 36, True)
        records.append([priority, rows, at36])
    return json.dumps(records, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent archive.")
    raw = capture()
    path = HERE / "crossings.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("Both orders in both priorities.", sha256(raw).hexdigest())
