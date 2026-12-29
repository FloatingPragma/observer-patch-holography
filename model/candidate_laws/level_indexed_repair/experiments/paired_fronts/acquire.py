"""Run ordinary level-indexed repair to settlement for every labelled launch."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from model.candidate_laws.level_indexed_repair import Settlement, VERSION, prepare

mount = runpy.run_path(str(HERE / "mount.py"))
CASES = {"3": (3, 2302, False, 4), "2": (2, 382, False, 4),
         "reverse": (3, 2302, True, 4), "thin": (3, 2302, False, 2),
         "202": (202, 1338, False, 4)}


def sample(key, blind=False):
    level, origin, reverse, stock = CASES[key]
    options = dict(level=level, seed=1477, placement=1, reverse_priority=reverse, stock=stock)
    a = prepare(**options)
    graph = {int(i): a.near[i].tolist() for i in np.flatnonzero(a.active)}
    panel, beacons = mount["choose"](graph, origin)
    roster = panel + beacons
    if blind:
        roster += mount["opposite"](graph, origin, panel, beacons)
    digest = sha256()
    for values in (a.near, a.priority, a.stock, a.hand):
        digest.update(values.tobytes())

    def shoot(probes):
        mask = np.zeros_like(a.mask)
        sources = beacons+probes
        assert len(set(sources)) == len(sources) and all(t in graph for t in sources)
        for k, u in enumerate(sources):
            mask[u] = 1 << k
        run = replace(a, sources=sources, mask=mask)
        bank = Settlement(run).advance()
        assert bank.settled and VERSION == "level_indexed_repair/0.1"
        signature = bank.fingerprint()
        other = Settlement(run).advance(reverse=True)
        assert other.settled and signature == other.fingerprint()
        return bank, signature

    main, signature = shoot([])
    # Save the opening's unmodified books once. Every subsequent exposure
    # retains the contact order but changes the payloads and page writers.
    baseline = {u: [graph[u], a.priority[u].tolist(), main.words(u)[:120].tobytes().hex()]
                for u in graph}
    contacts = len(main.tape)
    sequence = main.tape & 7
    del main
    lines = {}
    if blind:
        settings = [[u] if u == v else [u, v]
                    for u, v in combinations_with_replacement(panel, 2)]
    elif key == "thin":
        # Fix the enrolled menu before changing the preparation.
        with gzip.open(HERE / "fronts-3.json.gz") as f:
            settings = [row[0] for row in json.load(f)["trials"]]
    else:
        for u in panel:
            raw = bytes.fromhex(baseline[u][2])
            receipts = [v >> 3 for v in raw if v % 8 >= 3]
            lines[u] = next(j//3 for j, v in enumerate(receipts) if v & 1)
        settings = [[u] if u == v else [u, v]
                    for u, v in product(panel, repeat=2) if lines[u] == lines[v]]
    trials = []
    print("Roster", key, beacons, len(settings), contacts, flush=True)
    for probes in settings:
        bank, fp = shoot(probes)
        assert np.array_equal(bank.tape & 7, sequence)
        # Read all three beacons and the entire local panel. Preserve the
        # original writer and credit of the first page for labels 8 and 16.
        books = [bank.words(u)[:72].tobytes().hex() for u in roster]
        pages = [int(bank.page[u, 9]) for u in roster]
        trials.append([probes, fp, books, pages])
        del bank
    result = dict(law=VERSION, origin=origin, options=options, panel=panel, beacons=beacons,
                names=[a.address(i) for i in roster], physical=digest.hexdigest(),
                contacts=contacts, baseline=signature, books=baseline, trials=trials)
    if blind:
        result["opposite"] = roster[-3:]
        # Reuse the already archived baseline and check it before omitting it.
        with gzip.open(HERE / f"fronts-{key}.json.gz") as f:
            original = json.load(f)
        assert original["baseline"] == signature
        assert original["books"] == {str(u): row for u, row in result.pop("books").items()}
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", choices=CASES)
    p.add_argument("--blind", action="store_true")
    p.add_argument("--record", action="store_true", help="create new trial files only")
    opt = p.parse_args()
    choices = ("3", "202", "thin") if opt.blind else CASES
    if opt.case and opt.case not in choices:
        p.error("No six-receiver exposure for this case.")
    for key in ([opt.case] if opt.case else choices):
        row = sample(key, opt.blind)
        raw = json.dumps(row, sort_keys=True, separators=(",", ":")).encode()
        prefix = "blind" if opt.blind else "fronts"
        target = HERE / f"{prefix}-{key}.json.gz"
        if opt.record:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(target.read_bytes())
        print("Checked", key, sha256(raw).hexdigest(), target.stat().st_size, flush=True)
