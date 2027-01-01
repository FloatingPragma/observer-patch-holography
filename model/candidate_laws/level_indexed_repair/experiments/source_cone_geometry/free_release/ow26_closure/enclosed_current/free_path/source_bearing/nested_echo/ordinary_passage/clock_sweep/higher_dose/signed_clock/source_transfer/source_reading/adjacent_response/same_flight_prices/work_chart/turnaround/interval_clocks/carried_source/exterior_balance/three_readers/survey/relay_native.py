"""Follow the unmarked probe at 52 with ordinary payments on three pasts."""
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent/"dormant/acquire.py"))
B = run_path(str(HERE/"restore_native.py"))
N, C = A["N"], A["C"]
RELAYS = {270: (270, 221, 327), 268: (268, 219, 323)}


def collect(callers):
    data, roster = {}, {}
    refs = {0: C["load"]("census.json.gz")["trials"]["original"]["52"]}
    for h, name in ((270, "books"), (268, "second")):
        refs[h] = C["load"]("dormant/"+name+".json.gz")["original"]["trials"]["52"]

    def follow(bank, label, arm, reverse):
        if label != "at25" or arm != "original":
            return
        for h in refs:
            prepared, past = A["prepare"](bank, bool(h), reverse, RELAYS[h or 270])
            after, probe = B["purchase"](prepared, 52, reverse, roster)
            base = C["plain"](refs[h])
            for k in ("purchase", "books"):
                assert probe[k] == base[k]
            for key, rows in base["readings"].items():
                assert rows == [r[1:] for r in probe["arrivals"] if r[0] == int(key)]
            tests = {}
            for caller in callers:
                live = after
                train = []
                for _ in range(12):
                    live, log = B["purchase"](live, caller, reverse, roster)
                    train.append(log)
                tests[str(caller)] = train
            case = dict(past=past, probe=probe, trains=tests)
            assert data.setdefault(str(h), case) == case
            print("Earlier payer", h, "reverse", reverse, flush=True)
            for caller in callers:
                rows = {h: [] for h in (14, 31, 46)}
                for item in [probe]+tests[str(caller)]:
                    prev = item["purchase"][0]
                    for dest, t, a, b in item["arrivals"]:
                        if dest in rows:
                            rows[dest].append((prev,t,a,b))
                        prev = dest
                print(caller, [(home,len(row),row[:5]) for home,row in rows.items()])
    assert N["collect"](reporter=25, follow=follow) == C["load"]("../books.json.gz")
    assert len(data) == 3
    return json.dumps(dict(trials=data, roster=roster), sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    path = HERE/"relay.json.gz"
    raw = collect((7, 52))
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
