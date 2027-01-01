"""Register one reporter at a time with 131, holding the signed books fixed."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RADAR = HERE.parents[2] / "openRSI/switch/transit/intake/dial/radar/"
F = run_path(str(RADAR.parent / "returns/peer/drift/pulses/further.py"))
OUT = HERE / "reports.json.gz"
PEERS = (96, 168, 170, 174)


def run(control=False):
    d = run_path(str(RADAR / "dispatch_acquire.py"))
    for row in d["SET"]["NATIVE"]["SOURCE"].values():
        assert row["collar"]["grants"].setdefault("135", 0) == 0
    buyers = d["BUYERS"]
    old = F["D"]["archive"]("further", F["FURTHER"])
    out = {}
    if control:
        raw = decompress(OUT.read_bytes())
        assert (
            sha256(raw).hexdigest()
            == "60c3a569cb42131d7d138eeca02718bbed384c4914c341f2aa826f6dcf989c87"
        )
        original = json.loads(raw)
    for label, menu in [
        ("further7", [(u,) for u in buyers]),
        ("two", list(combinations_with_replacement(buyers, 2))),
    ]:
        if control and label == "further7":
            continue
        plan = {
            label + "-" + "-".join(map(str, order)): (
                (46, 14, 1),
                *((None, u, 7) for u in buyers),
                *((None, t, 1) for t in order),
                (None, 135, 2),
            )
            for order in menu
        }
        rows = {}
        for peer in (
            PEERS if label == "further7" else ((170, 100) if control else (174,))
        ):
            d["take"](rows, "B", d["SET"]["SOURCE"]["B"], plan, None, ((peer, 131),))
            print(label, peer, len(rows), flush=True)
        for k, item in rows.items():
            if label == "further7":
                assert item["panel"] == old[k]["panel"]
                assert item["marks"]["131"] == old[k]["marks"]["131"]
                del item["panel"]
            if control:
                assert item.pop("panel") == original[k]["panel"]
            out[k] = item
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    for control, path in ((True, HERE / "control.json.gz"), (False, OUT)):
        raw = run(control)
        if "--record" in sys.argv and not path.exists():
            with path.open("xb") as dst:
                dst.write(compress(raw, mtime=0))
        assert raw == decompress(path.read_bytes())
        print(sha256(raw).hexdigest())
