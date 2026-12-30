"""Read four preparations predicted to have the same grounded door response."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ACQUIRE = run_path(str(HERE / "acquire.py"))
RIG = ACQUIRE["RIG"]
SITE = ACQUIRE["SITE"]


def campaign(width, sense, prior):
    flight, (cut,) = RIG["FORK"]["catch"](
        width, sense, SITE["P"], True, stop_numbers=(7,)
    )
    assert json.loads(json.dumps(flight)) == prior["flight"]
    base, preparation = RIG["commissioned"](cut, SITE["N"])
    assert json.loads(json.dumps(preparation)) == prior["preparation"]
    rows = {}
    for sources in ("N", "WWW", "PPP", "ZZZ"):
        lab = RIG["copy"](base)
        prelude = ACQUIRE["exposure"](lab, funds=tuple(SITE[u] for u in sources))
        row = dict(prelude=prelude, start=prelude["after"])
        row.update(ACQUIRE["continuations"](lab))
        rows[sources] = row
    # This also matches absolute local ticket indices in the reused reference arm.
    control = prior["preludes"]["N"]["idle"]
    assert all(json.loads(json.dumps(v)) == control[k] for k, v in rows["N"].items())
    return dict(flight=flight, preparation=preparation, rows=rows)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a missing archive.")
    prior = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    result = {}
    for width, sense in ((5, 1), (6, -1)):
        key = f"{width}/{sense}"
        result[key] = campaign(width, sense, prior[key])
        print(f"Replayed four admissions on {key}", flush=True)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "three.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw


if __name__ == "__main__":
    main()
