"""Repeat the native W purchase and retain only the extension."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def coverage(lab, width, paths):
    """Check the collar against forecast addresses, without reading a run."""
    mesh, _, _ = lab["LAB"]["RIG"]["opening"](0, 1, width)
    homes = set(mesh.names)
    points = {u for p in paths.values() for u in p}
    absent = {u for u in points if u//2 not in homes}
    partial = absent | {u for u in points if any(v//2 not in homes for v in lab["CHART"](u))}
    hits = [i for (_, i), p in paths.items() if not partial.isdisjoint(p)]
    return len(points), len(absent), len(partial), min(hits, default=None)


def capture():
    lab = run_path(str(HERE.parent / "acquire.py"))
    paths = run_path(str(HERE / "predict.py"))["predict"]()
    assert coverage(lab, 10, paths) == (128, 5, 12, 42)
    for width in (14, 16):
        assert coverage(lab, width, paths) == (128, 0, 0, None)
    short = lab["capture"](10, launches=41)
    full = lab["capture"](14, launches=75)
    assert full == lab["capture"](16, launches=75)
    assert short["visitor"] == full["visitor"]
    assert short["cases"].keys() == full["cases"].keys()
    assert all(full["roster"][u] == item for u, item in short["roster"].items())
    for key, case in short["cases"].items():
        assert case["readings"] == full["cases"][key]["readings"]
        assert case["shots"] == full["cases"][key]["shots"][:41]
    early = json.loads(decompress((HERE.parent / "sealed.json.gz").read_bytes()))
    assert early["visitor"] == full["visitor"]
    assert full["cases"].keys() == early["cases"].keys()
    for u, chart in early["roster"].items():
        assert full["roster"].pop(u) == dict(chart, doors=tuple(chart["doors"]))
    extra = {}
    for key, case in full["cases"].items():
        old = early["cases"][key]
        assert case["readings"] == old["readings"]
        assert case["shots"][:17] == old["shots"]
        extra[key] = case["shots"][17:]
        assert len(extra[key]) == 58
    return dict(roster=full["roster"], cases=extra)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive once.")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "later.json.gz"
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(raw), sha256(raw).hexdigest())
