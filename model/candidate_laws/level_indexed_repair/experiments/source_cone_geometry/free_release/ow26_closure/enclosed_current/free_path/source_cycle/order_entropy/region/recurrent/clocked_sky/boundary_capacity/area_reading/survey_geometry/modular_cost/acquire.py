"""Run each funded circuit twice, with and without the restoring survey."""
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BANK = run_path(str(HERE.parents[1] / "common_receipts/acquire.py"))["BANK"]


def acquire():
    arms = json.loads((HERE / "forecast.json").read_text())
    out = {}
    warm = BANK["F"]["WARM"]
    probe = [0]*6
    for name, plan in arms.items():
        for order in ("original","exchanged"):
            payers = plan[order]*2
            regular = BANK["acquire"]([*warm,*payers])
            program = list(warm)+probe
            for payer in payers:
                program.extend([payer,*probe])
            surveyed = BANK["acquire"](program)
            out[name,order] = {"ordinary":regular,"surveyed":surveyed}
    return {"/".join(k):v for k,v in out.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Use assertions. --record creates the archive.")
    data = json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    dst = HERE/"books.json.gz"
    if sys.argv[1:]:
        with dst.open("xb") as stream:
            stream.write(gzip.compress(data,mtime=0))
    assert gzip.decompress(dst.read_bytes()) == data
    print("Eight continuous banks reproduced, with both returns across each circuit boundary.")
