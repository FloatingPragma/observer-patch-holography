"""Register eight pairs on the five archived purchases. Check every signed entry."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parents[1] / "marks.py"))
NATIVE = M["LAB"]["NATIVE"]
CASES = ("A", "0", "5", "14", "B")


def trial(reverse, priority, reference, pair):
    moved = ((46, 14, 1),)
    extra = {str(v): (*moved, (None, v, 1)) for v in (0, 5, 14)}
    output = {}
    for arm, orders in [(M["A"], {"A": moved, **extra}), (M["B"], {"B": moved})]:
        runs = NATIVE["record"](
            reverse, priority, readers=pair, transfers=orders, arms=(arm,)
        )[arm]
        for key, row in runs.items():
            output[key] = row.pop("front")
            assert dict(row, front=reference[key]["front"]) == reference[key]
    assert tuple(output) == CASES
    if pair == (186, 131):
        reports = [output[k]["186"][7:9] for k in CASES]
        print(priority, reverse, reports, flush=True)
        assert reports == [[55, 55], [58, 58], [57, 60], [59, 59], [56, 56]]
    return output


def main():
    raw = decompress((HERE.parents[1] / "marks.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    output = {}
    for mode, reference in json.loads(raw).items():
        pairs = [(186, u) for u in (7, 25, 67, 69, 131)] + [
            (172, u) for u in (145, 149, 233)
        ]
        rows = output[mode] = {}
        for pair in pairs:
            a = trial(False, mode == "1", reference, pair)
            assert a == trial(True, mode == "1", reference, pair)
            rows["-".join(map(str, pair))] = a
            print(mode, pair, "both traversals", flush=True)
    path = HERE / "pairs.json"
    payload = json.dumps(output, sort_keys=True, separators=(",", ":")) + "\n"
    if sys.argv[1:] and not path.exists():
        with path.open("x") as dest:
            dest.write(payload)
    assert path.read_text() == payload
    print(sha256(payload.encode()).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates a missing archive.")
    main()
