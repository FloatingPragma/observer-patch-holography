"""Register the original eight tests and each later test on fresh purchases."""

from gzip import GzipFile, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
SOURCE = run_path(str(LAB["LOOPS"] / "source.py"))
ARMS = SOURCE["A"], SOURCE["B"]
PAIRS = (0, 5), (12, 31), (14, 29), (27, 71)
PRIVATE = ("52", "79", "83", "108", "110")


def measure(turn, pairs, reader=75, arms=ARMS):
    grants = {f"{x}-{y}": ((46, 14, 1), (None, x, 1), (None, y, 1)) for x, y in pairs}

    def run(reverse):
        return LAB["NATIVE"]["record"](
            reverse,
            False,
            readers=(110, reader),
            transfers=grants,
            arms=arms,
            turn=turn,
        )

    panel = run(False)
    assert panel == run(True)
    return panel


def save(name, data):
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / (name + ".json.gz")
    if sys.argv[1:] and not path.exists():
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
        ):
            z.write(raw)
    assert decompress(path.read_bytes()) == raw
    print(name, len(raw), sha256(raw).hexdigest())


def batch(prefix, pairs, settings):
    outside, withheld = {}, {}
    for mode, turn in settings:
        panel = measure(turn, pairs)
        for tag, arm in zip("AB", ARMS, strict=True):
            for pair, record in panel[arm].items():
                key = f"{mode}/{tag}/{pair}"
                hidden = {v: record["words"].pop(v) for v in PRIVATE}
                withheld[key] = dict(
                    words=hidden, front=record.pop("front"), loss=record.pop("loss")
                )
                outside[key] = record
    assert len(outside) == len(pairs) * len(settings) * 2
    save(prefix + "outside", outside)
    save(prefix + "withheld", withheld)


def main():
    batch("", PAIRS, (("plain", ()), ("turn", (79,))))
    buyers = (0, 5, 12, 14, 25, 27, 29, 31, 44, 46, 50, 71)
    rest = [p for p in combinations(buyers, 2) if p not in PAIRS]
    assert len(rest) == 62
    batch("more-", rest, (("plain", ()),))
    readings(list(combinations(buyers, 2)))
    stress(buyers, 3)
    stress(buyers, 4)


def readings(pairs):
    arms = (*ARMS, SOURCE["C"])
    records = {}
    probes = {}
    for reader in (75, 5, 19, 57, 137):
        trial = measure((), pairs, reader, arms)
        for tag, arm in zip("ABC", arms, strict=True):
            for pair, entry in trial[arm].items():
                k = f"plain/{tag}/{pair}"
                probes.setdefault(k, {})[str(reader)] = entry.pop("front")["110"]
                assert entry == records.setdefault(k, entry)
    save("third", {k: r for k, r in records.items() if "/C/" in k})
    save("probes", probes)
    extra = {}
    for reader in (3, 29):
        trial = measure((), pairs, reader, arms)
        for tag, arm in zip("ABC", arms, strict=True):
            for pair, entry in trial[arm].items():
                k = f"plain/{tag}/{pair}"
                extra.setdefault(k, {})[str(reader)] = entry.pop("front")["110"]
                assert entry == records[k]
    save("two", extra)


def stress(buyers, size):
    arms = (*ARMS, SOURCE["C"])
    readings = {}
    grants = {
        "-".join(map(str, s)): ((46, 14, 1), *((None, u, 1) for u in s))
        for s in combinations(buyers, size)
    }
    hashes = {}
    for reader in (3, 29, 137, 75):
        for reverse in (False, True):
            for tag, arm in zip("ABC", arms, strict=True):
                trials = LAB["NATIVE"]["record"](
                    reverse, False, readers=(110, reader), transfers=grants, arms=(arm,)
                )[arm]
                for triple, entry in trials.items():
                    key = tag + "/" + triple
                    result = entry.pop("front")["110"]
                    assert (
                        readings.setdefault(key, {}).setdefault(str(reader), result)
                        == result
                    )
                    digest = sha256(
                        json.dumps(entry, sort_keys=True).encode()
                    ).hexdigest()
                    assert hashes.setdefault(key, digest) == digest
    save("stress" if size == 3 else "four", dict(marks=readings, digests=hashes))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes each archive once.")
    main()
