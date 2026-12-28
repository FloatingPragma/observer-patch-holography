"""Send enrolled bits from each physical flight and decode only O's own pages."""

import argparse
import gzip
import json
import math

from measure import HERE, B, M, N, O, decode, run_arm, sensor


def read_bit(row):
    # The receiver has no access to route, source mask, local analogue or bit value.
    events = [e for r in row for e in decode(r) if e[0] == "receive"]
    assert [e[2] for e in events] == [1, 2, 3]
    order = tuple(e[1] for e in events)
    return {(M, B, N): 0, (B, M, N): 1}[order]


def run():
    protocols = (("short", "locked4"), ("detour", "locked4"), ("short", "local5"))
    results, pages = {}, {}
    for launch, setting in protocols:
        label = f"{launch}/{setting}"
        results[label], pages[label] = {}, {}
        for q in ("sine", "cosine"):
            raw, compressed = 0, []
            for bit in range(24):
                trial = run_arm(launch, True, setting, quadrature=q, bit=bit)
                assert trial["meterInput"] == [("receive", 2937, 1, 0, None)]
                row = [r[str(O)] for r in trial["phases"].values() if str(O) in r]
                raw += read_bit(row) << bit
                compressed.append(row)
            signed = raw if raw < 1 << 23 else raw - (1 << 24)
            assert signed == trial["signedWord"]
            results[label][q] = signed
            pages[label][q] = compressed
    short, long, delayed = (results[f"{a}/{b}"] for a, b in protocols)
    assert short == long and all(short[k] != delayed[k] for k in short)

    def phase(words):
        return math.atan2(words["sine"], words["cosine"])

    bound = 2 * math.asin(math.sqrt(2) / (2 * sensor.FULL_SCALE))
    report = dict(
        phaseBoundRadians=bound,
        localDwellPhaseChangeRadians=phase(delayed) - phase(short),
        decoded=results,
        independentExposures=144,
    )
    return dict(report=report, readerPages=pages)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    page = HERE / "quadratures.json.gz"
    encoded = json.dumps(data, separators=(",", ":")).encode()
    if args.write:
        page.write_bytes(gzip.compress(encoded, mtime=0))
    else:
        assert json.loads(gzip.decompress(page.read_bytes())) == data
    print(json.dumps(data["report"], indent=2))
