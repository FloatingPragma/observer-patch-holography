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


def collect(callers, reporter=25):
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
                width = 3 if reporter == 25 else 2
                assert [r[:width] for r in rows] == [
                    r[1:width+1] for r in probe["arrivals"] if r[0] == int(key)]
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
    assert N["collect"](reporter=reporter, follow=follow) == C["load"]("../books.json.gz")
    assert len(data) == 3
    return json.dumps(dict(trials=data, roster=roster), sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    for name, callers, reporter in (
        ("relay", (7, 52), 25), ("relay_held", (18, 16, 33, 35, 79), 25),
        ("relay_new", (0, 3, 5, 25), 25),
        ("relay_five", (7, 52, 18, 16, 33, 35, 79, 0, 3, 5, 25), 5),
        ("relay_payer", (1, 2, 6, 12, 29, 50, 27, 71), 5),
    ):
        path = HERE/(name+".json.gz")
        raw = collect(callers, reporter)
        if sys.argv[1:] and name == "relay_payer":
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
