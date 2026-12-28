"""Read the three-valued meter with fresh paid probes after both task windows close."""

import argparse
import gzip
import json

from acquire import HERE, acquire, sphere


# The calibrated finite support of the particle team's meter on the physical chart.
SUPPORT = (
    32670726,
    32674318,
    32674326,
    32674330,
    32674332,
    32674362,
    32674364,
    32674382,
    32674392,
    32674394,
    32674402,
    32674404,
    32674410,
    32674412,
    32674430,
    32676864,
    32676866,
    32676880,
    32676882,
    32676884,
    32676894,
    32676930,
    32676932,
    32676938,
    32676940,
    32676958,
    32676982,
    33358336,
    33358340,
    33360896,
    33360898,
    33360904,
    33360908,
    33360932,
    33360944,
    33360946,
)


def run(width):
    reporters = sorted(
        set(SUPPORT)
        | {v for u in SUPPORT for v in sphere.chart(u) if not sphere.drain(v // 2)}
    )
    assert len(reporters) == 85
    full = acquire(width, reporters)
    with gzip.open(HERE / "books.json.gz") as stream:
        original = json.load(stream)
    # The wider apparatus must give exactly the same science and closing records.
    probes = [r.pop("probe") for r in full["exposures"]]
    assert full["exposures"] == original["exposures"]
    for roster, prior in zip(full["rosters"], original["rosters"]):
        assert all(roster[u] == data for u, data in prior.items())
    return dict(
        probes=probes, rosters=full["rosters"], support=SUPPORT, reporters=reporters
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions for verification.")
    rows = run(7)
    assert rows == run(10)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "inventory.json.gz"
    if args.record and not out.exists():
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(f"{len(rows['probes'])} inventories read on both collars.")
