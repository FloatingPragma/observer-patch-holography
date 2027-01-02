"""On the paired and repeated purchases, listen to 50 at 77 and at 143."""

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
    doubled = [f"{i}-{i}" for i in LAB["TEST"]["BUYERS"]]
    records = collect(doubled, (106, 77))
    for tag, other in collect(doubled, (106, 143)).items():
        one = records[tag].pop("front")
        two = other.pop("front")
        assert records[tag] == other
        records[tag]["traces"] = [one["106"], two["106"]]

    cases = pairs | records
    reports = {}
    for receiver in ("77", "143"):
        for tag, observed in collect(cases, (50, int(receiver))).items():
            reports.setdefault(tag, {})[receiver] = observed.pop("front")[receiver]
            assert observed == {k: v for k, v in cases[tag].items() if k != "traces"}

    raw = json.dumps([records, reports], sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "ticks.json.gz"
    if "--record" in sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(len(records), len(reports), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    main()
