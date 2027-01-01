"""Continue the original registration at 7 without another grant or instrument."""
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
R = run_path(str(HERE.parent / "read.py"))


def capture():
    E = run_path(str(HERE.parent / "relay.py"))
    data = R["data"]()
    records = {}
    for ids, rev, name, src in A["BASE"]["peer_sources"](7, anchor=54):
        if name not in data:
            continue
        panels = {}
        for label, panel in data[name].items():
            k, e = map(int, label.split("/"))
            cut = A["prepare"](src, ids, rev, e, k)
            cases = {}
            for key, row in panel["arms"].items():
                old = row["journals"]["7"]
                if R["credits"](old["events"])[262]["latestForeignCredit"] != 148:
                    continue
                s, m, z = map(int, key.split("/"))
                bank, stops = A["run"](cut, ids, rev, e, s, m, z)
                extra = {}
                for u in (7, 54):
                    start = A["index"](cut, ids[u])
                    stop = stops[str(u)]
                    book = A["journal"](bank, ids[u], start, stop+6)
                    previous = row["journals"][str(u)]
                    assert book["prefix"] == previous["prefix"]
                    assert book["events"][:-6] == previous["events"]
                    extra[str(u)] = book["events"][-6:]
                for u in (7, 16, 33, 54):
                    tape = bank.words(ids[u])[A["index"](cut, ids[u]):stops[str(u)]]
                    assert tape.tobytes().hex() == row["words"][str(u)]
                extended = {"words": {str(u): bank.words(ids[u])[
                    A["index"](cut, ids[u]):stops[str(u)]+3].tobytes().hex()
                    for u in (7, 16)}}
                E["contact"](extended, 16, 2, 7, 1, 6)
                cases[key] = extra
            assert len(cases) == 9
            panels[label] = cases
        assert records.setdefault(name, panels) == panels
        print(name, rev, flush=True)
    assert records.keys() == data.keys()
    return A["dump"](records)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create the archive once.")
    raw = capture()
    path = HERE / "seven.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0, compresslevel=4))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
