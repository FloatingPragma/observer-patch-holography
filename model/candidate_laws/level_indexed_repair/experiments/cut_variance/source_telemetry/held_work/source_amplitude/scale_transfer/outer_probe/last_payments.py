"""Read the last cold outgoing ticket at both its endpoints before the source opens."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[4]
sys.path.insert(0, str(CUT / "source_telemetry/held_work"))
from measure import Settlement, prepare  # noqa: E402

sys.path.insert(0, str(CUT.parent))
from cut_variance.shared.measure import rims  # noqa: E402


def capture():
    out = {}
    for seed in (1499, 1500, 1501):
        bank = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        baseline = (
            CUT
            / ("nested_sources" if seed == 1501 else "")
            / f"books-202-{seed}.json.gz"
        )
        original = json.loads(gzip.decompress(baseline.read_bytes()))
        sites = {int(h): v for h, v in original["sites"].items()}
        region, rim = list(rims(sites, original["sink"]))[8]
        words = {h: bank.words(h).tobytes() for h in region | {v for h, v in rim}}
        receipts = {}
        for h in sorted(region):
            local = words[h]
            side = local[-1] & 7
            assert side < 3 and len(local) == sites[h]["credit"] + sites[h]["debit"]
            assert (side + 1) % 3 == sites[h]["hand"]
            ordinal = sum((byte & 7) == side for byte in local)
            assert ordinal == sites[h]["sent"][side]
            dest = sites[h]["near"][side]
            gate = 3 + sites[dest]["priority"].index(h)
            matching = [
                i for i, value in enumerate(words[dest], 1) if (value & 7) == gate
            ]
            assert len(matching) == ordinal
            receive_version = matching[-1]
            assert words[dest][receive_version - 1] >> 3 == local[-1] >> 3
            receipts[h] = [side, ordinal, len(local), dest, receive_version]
        out[seed] = receipts
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")) + "\n"
    target = HERE / "last_payments.json"
    if args.record:
        target.write_text(raw)
    assert target.read_text() == raw
    print("435 final pre-source issues and matching neighbour receipts verified.")
