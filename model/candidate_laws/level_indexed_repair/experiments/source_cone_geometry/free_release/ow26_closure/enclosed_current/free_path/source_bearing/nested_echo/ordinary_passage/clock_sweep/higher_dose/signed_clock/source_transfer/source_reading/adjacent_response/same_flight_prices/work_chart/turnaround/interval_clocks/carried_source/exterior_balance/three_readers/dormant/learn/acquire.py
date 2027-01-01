"""Extend the frozen three-reader forecast to the other seven initial buyers."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parents[1] / "survey/relay_native.py"))
A, B, C, N, RELAYS = (L[k] for k in ("A", "B", "C", "N", "RELAYS"))
TARGETS = {31: 108, 14: 162, 46: 93}


def plain(flight):
    return dict(
        flight,
        books={
            k: bytes(b % 8 for b in bytes.fromhex(w)).hex()
            for k, w in flight["books"].items()
        },
    )


def collect(tagged=False):
    references = {0: C["load"]("census.json.gz")["trials"]["original"]}
    for h, name in ((270, "books"), (268, "second")):
        references[h] = C["load"]("dormant/" + name + ".json.gz")["original"]["trials"]
    data, roster = {}, {}

    def follow(bank, label, arm, reverse):
        if label != "at25" or arm != "original":
            return
        for h, refs in references.items():
            prepared, past = A["prepare"](bank, bool(h), reverse, RELAYS[h or 270])
            if tagged:
                assert not prepared.mask.any()
                assert prepared.credit[270] == prepared.credit[268] == 1
                prepared.mask[270] = 1
                prepared.mask[268] = 2
            cases = {}
            for buyer in (16, 29, 33, 35, 48, 54, 75):
                after, probe = B["purchase"](prepared, buyer, reverse, roster)
                ref = C["plain"](refs[str(buyer)])
                assert all(plain(probe)[k] == ref[k] for k in ("purchase", "books"))
                for u, readings in ref["readings"].items():
                    assert [
                        a[1:] for a in probe["arrivals"] if a[0] == int(u)
                    ] == readings
                flights = {}
                for caller in (7, 52, 0, 25, 33):
                    live, train = after, []
                    while len(train) < 12 and any(
                        live.credit[r] < k for r, k in TARGETS.items()
                    ):
                        live, report = B["purchase"](live, caller, reverse, roster)
                        train.append(report)
                    flights[str(caller)] = train
                cases[str(buyer)] = dict(probe=probe, trains=flights)
            case = dict(past=past, cases=cases)
            assert data.setdefault(str(h), case) == case
            print(h, reverse, flush=True)

    assert N["collect"](reporter=25, follow=follow) == C["load"]("../books.json.gz")
    return json.dumps(
        dict(trials=data, roster=roster), sort_keys=True, separators=(",", ":")
    ).encode()


def subset(raw):
    d = json.loads(raw)
    homes = set()
    for row in d["trials"].values():
        for trial in row["cases"].values():
            trial["trains"] = {k: trial["trains"][k] for k in ("7", "52")}
            for op in [trial["probe"]] + sum(trial["trains"].values(), []):
                homes.update(op["books"])
    d["roster"] = {k: v for k, v in d["roster"].items() if k in homes}
    return d


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. --record writes the extended experiment once."
        )
    old = decompress((HERE / "books.json.gz").read_bytes())
    reference = collect()
    assert json.loads(old) == subset(reference)
    raw = collect(True)
    checked = json.loads(raw)
    for item in checked["trials"].values():
        for row in item["cases"].values():
            row["probe"] = plain(row["probe"])
            row["trains"] = {k: list(map(plain, t)) for k, t in row["trains"].items()}
    assert json.loads(reference) == checked
    path = HERE / "marks.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
