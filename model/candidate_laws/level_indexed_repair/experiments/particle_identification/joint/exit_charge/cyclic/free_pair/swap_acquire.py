"""Two grants in opposite orders, followed by one common grant and a joint probe."""

import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from order_acquire import prepare_prefix, reserve, stage


def collect(level, rev, old):
    start, data = prepare_prefix(level, rev)
    assert all(value == old[key] for key, value in data.items())
    pairs = {}
    for prefix in ("", "AABB" if level == 0 else "A"+"B"*35):
        pair = pairs[prefix] = {}
        parent = start
        if prefix:
            parent = reserve(start, {0: prefix.count("A"), start.a.bea: prefix.count("B")})
            pair["before"], _ = stage(parent, prefix)
        for word in ("AB", "BA"):
            bank = reserve(parent, {0: 5, parent.a.bea: 4})
            trial = pair[word] = {}
            for key, programme in (("pair", word), ("after", "A"), ("probe", "***")):
                trial[key], _ = stage(bank, programme)
                # The lane is a service check, never part of the recipients' records.
                trial[key+"_lane"] = int(bank.progress[0]) % 2
            assert not bank.remaining
            trial["funding"] = sorted([u, v, list(values)]
                                      for (u, v), values in bank.funding_log.items())
    return pairs


def run(record):
    old = json.loads(gzip.decompress((HERE / "order.json.gz").read_bytes()))
    data = {k: collect(int(k[0]), bool(int(k[2])), block) for k, block in old.items()}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "swap.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both swap experiments and both intersecting controls match.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    run(bool(sys.argv[1:]))
