"""Extend the funding at P. Keep both registered readers and the ordinary service."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MIX = run_path(str(HERE.parents[1] / "acquire.py"))
ECHO = run_path(str(HERE.parent / "acquire.py"))
F = MIX["F"]
ORDERS = ("FS", "FX", "YS", "YX", "VS", "VX", "WS", "WX")


def acquire(echo, *, extra=False):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    data = []
    for sites in MIX["APP"]["SITES"]:
        y, h = sites[6], sites[1]
        a, lookup = F["REG"]["register"](base, ids, readers=(y, h))
        lab = dict(sites=sites, w=y, chart={}, runs={})
        if extra:
            tasks = [("FS", q) for q in (95, 111, 127, 135)]
        elif echo:
            tasks = [("VS" if y == 662980 else "FS", echo)]
        else:
            tasks = [(pair, None) for pair in ORDERS]
        for pair, contact in tasks:
            for reverse in (False, True):
                for suffix in (("early", "late") if contact else ("112",)):
                    if contact:
                        chart, run = ECHO["release"](
                            a, lookup, sites, pair, contact, int(suffix == "early"),
                            reverse, not extra, budget=112,
                        )
                    else:
                        chart, run = MIX["release"](a, lookup, sites, pair, reverse, 112)
                    for u, v in chart.items():
                        assert lab["chart"].setdefault(u, v) == v
                    key = f"{contact}{suffix}" if extra else pair + suffix
                    assert lab["runs"].setdefault(key, run) == run
            print(y, pair, contact, flush=True)
        data.append(lab)
    return data


if __name__ == "__main__":
    targets = {"extra": None, "late": 98, "double": 66, "books": None}
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing archives.")
    for label, echo in targets.items():
        raw = json.dumps(
            acquire(echo, extra=label == "extra"), sort_keys=True, separators=(",", ":")
        ).encode()
        path = HERE / (label + ".json.gz")
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest())
