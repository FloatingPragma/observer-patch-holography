"""Deliver the complete enrolled blocks to native forks of one verified warm start."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MASKS = (7, 13, 15)
PLAN = "df6775de74d64898d6530f547c112c0621b85dc0283106b0ec7fad2b1330def2"


def canonical(x):
    return json.dumps(x, separators=(",", ":"), sort_keys=True).encode()


def sign(i, w):
    return 1 if (i & w).bit_count() % 2 == 0 else -1


def schedules():
    for w in MASKS:
        baseline = [1 + int(sign(i, w) == 1) for i in range(16)]
        variants = [(0, 0, baseline)]
        for v in MASKS:
            for side in (-1, 1):
                variants.append(
                    (
                        v,
                        side,
                        [2 * c + side * sign(i, v) for i, c in enumerate(baseline)],
                    )
                )
        for v, side, counts in variants:
            slots = [
                i
                for layer in range(max(counts))
                for i, n in enumerate(counts)
                if layer < n
            ]
            yield dict(
                w=w, v=v, side=side, settings=slots, receipts=[None] * len(slots)
            )


def save(data, path):
    temporary = path.with_suffix(".tmp")
    temporary.write_bytes(gzip.compress(canonical(data), mtime=0))
    temporary.replace(path)


def mount(blocks, plan, plan_hash, filename, record):
    import numpy as np

    if not __debug__:
        raise RuntimeError("Enable assertions for native audits.")
    assert sha256((HERE / plan).read_bytes()).hexdigest() == plan_hash
    ann = next(p for p in HERE.parents if p.name == "annular_balance")
    fresh = HERE.parents[1] / "parity/fresh"
    lib = run_path(str(ann.parents[1] / "acquire.py"))
    verify = run_path(str(fresh / "read.py"))
    geo = verify["load"](ann.parents[1] / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in geo["sites"].items()}
    homes = sorted(sites)
    archive = verify["load"](fresh / "books.json.gz")["1525"]["arms"]
    spec = json.loads((fresh / "warm-manifest.json").read_text())["1525"]
    warm = run_path(str(fresh / "acquire.py"))["warm_archive"]
    base = lib["Settlement"](
        lib["prepare"](202, seed=1525, stock=4, reverse_priority=True)
    ).advance()
    assert base.settled and np.all(base.stock[homes] == 1)
    assert (
        np.array_equal(np.flatnonzero(base.a.active), homes)
        and base.a.sink == geo["sink"]
    )
    assert np.array_equal(base.near[homes], [sites[h]["near"] for h in homes])
    assert np.array_equal(base.priority[homes], [sites[h]["priority"] for h in homes])
    meta = warm(base, homes, spec, None, False)
    data = dict(plan=plan_hash, warm=meta, blocks=blocks, books={}, failures=[])
    dest = HERE / filename
    progress = HERE / filename.replace("books.json.gz", "incomplete.json.gz")
    try:
        for block in blocks:
            for slot, i in enumerate(block["settings"]):
                mask, donor = i // 2, 3 * (i % 2)
                grants = [
                    donor,
                    *(h for bit, h in enumerate((9, 4, 6)) if mask & (1 << bit)),
                ]
                key = f"{mask}/{donor}"
                try:
                    # settle reserves and restores a new ordinary native bank for this slot.
                    child = lib["settle"](base, grants)
                    words = lib["paid_words"](base, child)
                    digest = sha256(canonical(words)).hexdigest()
                    assert data["books"].setdefault(digest, words) == words
                    block["receipts"][slot] = digest
                    verify["audit_source"](key, words, sites, geo["sink"])
                    assert words == archive[key]["source"], (
                        "fresh journals differ from original"
                    )
                    del child
                except Exception as err:
                    data["failures"].append(
                        [
                            block["w"],
                            block["v"],
                            block["side"],
                            slot,
                            i,
                            type(err).__name__,
                            str(err),
                        ]
                    )
            if record:
                save(data, progress)
            print(
                block["w"],
                block["v"],
                block["side"],
                len(block["settings"]),
                flush=True,
            )
        assert warm(base, homes, spec, None, False) == meta
    finally:
        if record:
            save(data, progress)
    if data["failures"]:
        raise RuntimeError(
            f"{len(data['failures'])} failed slots; see retained progress"
        )
    if record:
        progress.replace(dest)
    else:
        assert canonical(data) == gzip.decompress(dest.read_bytes())
    print(
        f"Verified {sum(len(b['settings']) for b in blocks)} independent native clearings."
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    mount(list(schedules()), "PLAN.md", PLAN, "books.json.gz", args.record)


if __name__ == "__main__":
    main()
