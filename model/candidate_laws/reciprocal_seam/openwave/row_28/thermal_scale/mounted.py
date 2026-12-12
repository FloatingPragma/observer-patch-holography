"""Check exactly which field changes when replaying the frozen beacon instrument."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from ..beacon_observation import measure
from . import check

RUN = "level202-r3000"
RELEASE = "20261203-electric-seams-v1"
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
FROZEN = "5735f574a308bd1c36c808906237848c1e41dd2e27935437327d9dfb854e47c7"
OLD = "94063356c603f8ada936597fc05a5af3f8cfc921a9e7220ada3c99a9752e4509"
CURRENT = "ac7fd5a465c7db7dba96cd9bba65faa86b1dd4cee0568c6dfcdf692f71af6317"
PATH = Path(__file__).with_name("mounted.json")


def digest(obj):
    return sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def compare(old, new):
    """Require the known difference and equality of every other field."""

    def split(obj):
        data = json.loads(json.dumps(obj))
        return data["archive"]["material_sha256"].pop("rows.u8"), data

    a, x = split(old)
    b, y = split(new)
    assert (a, b) == (OLD, CURRENT)
    assert digest(x) == digest(y), "Another beacon field changed"
    return dict(
        frozen_rows_sha256=a,
        current_rows_sha256=b,
        common_fields_sha256=digest(x),
        current_receipt_canonical_sha256=digest(new),
    )


def verify(run):
    raw = (run / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == MANIFEST
    manifest = json.loads(raw)
    assert manifest["release"] == RELEASE
    frozen = check.read("beacon_observation/results.json", FROZEN)
    current = measure.run(run / "material")
    # The upstream instrument hashes each of the four material arrays
    # and the deposited central journal against the current journal receipt.
    for name, value in current["archive"]["material_sha256"].items():
        assert manifest["files"][f"{RUN}/material/{name}"]["sha256"] == value
    return dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=MANIFEST,
        frozen_receipt_sha256=FROZEN,
        journal_sha256=current["archive"]["journal_sha256"],
        **compare(frozen, current),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("run", type=Path)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    result = verify(args.run)
    if args.create:
        with PATH.open("x") as f:
            f.write(json.dumps(result, indent=2) + "\n")
    assert json.loads(PATH.read_bytes()) == result
    print("All fields match except archive.material_sha256.rows.u8")
    check.compare()
