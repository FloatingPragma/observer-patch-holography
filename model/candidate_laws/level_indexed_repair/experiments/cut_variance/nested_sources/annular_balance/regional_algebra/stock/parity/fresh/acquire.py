"""Settle the sixteen registered opening seeds and record both native survey stages."""

from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from struct import pack
import numpy as np

HERE = Path(__file__).resolve().parent
SEEDS = range(1510, 1526)


def warm_archive(bank, homes, spec, directory, record):
    # The prefix is headerless. For each known working home in numeric order
    # store a uint32 little-endian byte count and its native ordered paid words.
    tape = bytearray()
    for h in homes:
        raw = bank.words(h).tobytes()
        tape.extend(pack("<I", len(raw)))
        tape.extend(raw)
    assert (
        len(tape) == spec["rawBytes"] and sha256(tape).hexdigest() == spec["rawSHA256"]
    )
    assert int(bank.credit[4]) == spec["credit4"]
    if directory is not None:
        path = directory / spec["file"]
        if record and not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(gzip.compress(tape, compresslevel=5, mtime=0))
        archived = path.read_bytes()
        assert gzip.decompress(archived) == tape
    return dict(
        homes=len(homes),
        entries=len(tape) - 4 * len(homes),
        sha256=sha256(tape).hexdigest(),
    )


def acquire(ann, record, warm_dir):
    manifest = json.loads((HERE / "warm-manifest.json").read_text())
    cut = ann.parents[1]
    law = run_path(str(cut / "acquire.py"))
    pay = run_path(str(cut / "source_telemetry/held_work/measure.py"))["pay"]
    mount = run_path(str(ann / "regional_algebra/stock/exterior/acquire.py"))["mount"]
    original = json.loads(
        gzip.decompress((cut / "books-202-1500.json.gz").read_bytes())
    )
    sites = {int(h): t for h, t in original["sites"].items()}
    homes = sorted(sites)
    near = np.array([sites[h]["near"] for h in homes])
    priority = np.array([sites[h]["priority"] for h in homes])
    allrows = {}
    for seed in SEEDS:
        base = law["Settlement"](
            law["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        assert base.settled and int(base.a.sink) == original["sink"]
        assert np.array_equal(np.flatnonzero(base.a.active), homes)
        assert np.array_equal(base.near[homes], near) and np.array_equal(
            base.priority[homes], priority
        )
        assert np.all(base.stock[homes] == 1)
        opening = warm_archive(base, homes, manifest[str(seed)], warm_dir, record)
        arms = {}
        for mask in range(8):
            optional = [h for i, h in enumerate((9, 4, 6)) if mask & (1 << i)]
            for donor in (0, 3):
                s = law["settle"](base, [donor, *optional])
                assert s.settled and np.all(s.stock[homes] == 1)
                source = law["paid_words"](base, s)
                report = mount(law, pay, sites, s, source, "report")
                arms[f"{mask}/{donor}"] = dict(
                    source=source, exterior=report, startCredit4=int(s.credit[4])
                )
        allrows[str(seed)] = dict(warm=opening, arms=arms)
        print(
            "Settled",
            seed,
            "with",
            opening["entries"],
            "warm entries, 16 source histories and 16 subsequent reports.",
            flush=True,
        )
    return allrows


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--area", type=Path)
    cli.add_argument(
        "--warm-dir",
        type=Path,
        help="Directory with the complete archived warm tapes for byte comparisons",
    )
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    raw = json.dumps(
        acquire(ann.resolve(), o.record, o.warm_dir),
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    dest = HERE / "books.json.gz"
    if o.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Verified all 16 warm starts, 256 original completed histories and 256 subsequent exterior surveys."
    )
