"""Two remote changes to the initial door orders. No later grants or holds."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "replies.py"))
FILE = HERE / "prefix.json.gz"
CONTROL = HERE / "prefix_controls.json.gz"
CENTRE = 123592
RELAY = 123599
FIRST = (None, (129291, 1), (129380, 2))
SECOND = (None, (123614, 2), (129340, 1), (129340, 2))


def programmes(controls):
    if not controls:
        for flip in (False, True):
            for i, first in enumerate(FIRST):
                for j, second in enumerate(SECOND):
                    yield flip, i, j, (first, second)
        return
    for i, first in enumerate(((129291, 2), (129380, 1))):
        for j, second in enumerate((None, (123614, 1), (129340, 1))):
            yield False, i, j, (first, second)
    for step in (1, 2):
        for j in range(3):
            yield False, 1 + step, j, (FIRST[int(j != 0)], SECOND[j], (123637, step))


def readers(opening, index):
    """Move the monitored pair onto the contact. Preserve every physical priority."""
    import numpy as np

    assert not opening.sources
    names = opening.names.copy()
    home = index[CENTRE // 2]
    names[0], names[home] = names[home], names[0]
    where = np.arange(opening.sink + 1, dtype=np.int32)
    pos = 2 * home
    where[[0, 1, pos, pos + 1]] = [pos, pos + 1, 0, 1]
    priority = opening.priority[where]
    present = priority >= 0
    priority[present] = where[priority[present]]
    remapped = {h: i for i, h in enumerate(names)}
    bea = 2 * remapped[RELAY // 2] + RELAY % 2
    mesh = replace(
        opening, names=names, bea=bea, near=where[opening.near[where]],
        hand=opening.hand[where], stock=opening.stock[where],
        mask=opening.mask[where], active=opening.active[where], priority=priority,
    )
    assert mesh.address(0) == [str(CENTRE // 2), 0]
    assert mesh.address(bea) == [str(RELAY // 2), 1] and bea in mesh.near[0]
    return mesh, remapped


def replay(controls, *, monitored=False):
    from engine import Settlement, VERSION
    assert VERSION == "level_indexed_repair/0.1"
    sample = R["sample"]
    geometry = sample["geometry"]
    dist = geometry["region"]["region"](61797, 120)
    cert = geometry["certificate"]()
    assert all(cert[h] < 144 or d == 120 for h, d in dist.items())
    prepare = run_path(str(HERE / "gap_cones.py"))["prepare_region"]
    panel = R["region"](CENTRE, 4)
    assert all(dist[v // 2] <= 9 for v in panel)
    if monitored:
        path = CONTROL if controls else FILE
        original = json.loads(gzip.decompress(path.read_bytes()))
    runs = []
    for radius, reverse in ((118, False), (120, True)):
        template, index = prepare(86068, radius, dist)
        opening = template.a
        del template
        if monitored:
            opening, index = readers(opening, index)

        def local(v):
            return 2 * index[v // 2] + v % 2

        backwards = opening.priority.copy()
        for row in backwards:
            n = int((row >= 0).sum())
            row[:n] = row[:n][::-1]
        serial = 0
        for flip, i, j, changes in programmes(controls):
            hand = opening.hand.copy()
            for change in changes:
                if change:
                    v, steps = change
                    hand[local(v)] = (hand[local(v)] + steps) % 3
            priority = backwards if flip else opening.priority
            run = Settlement(replace(opening, hand=hand, priority=priority))
            run.advance(limit=106, reverse=reverse)
            assert not run.settled
            full = not controls and i == j and i < 2
            keep = panel if full else {CENTRE, 123599, 123594}
            words = {str(v): run.words(local(v)).tobytes().hex() for v in sorted(keep)}
            if monitored:
                assert original[serial][:4] == [flip, i, j, words]
                words = {
                    str(v): run.front[side, :run.credit[local(v)]].tolist()
                    for side, v in enumerate((CENTRE, RELAY))
                }
            run.advance(reverse=reverse)
            assert run.settled
            if not reverse:
                runs.append([flip, i, j, words, []])
            else:
                assert runs[serial][:4] == [flip, i, j, words]
            runs[serial][-1].append(run.fingerprint())
            serial += 1
            del run
        print(radius, serial, flush=True)
    return runs


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", action="store_true")
    parser.add_argument("--readers", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    sys.path.insert(0, str(HERE.parents[2]))
    path = CONTROL if args.controls else FILE
    if args.readers:
        path = path.with_name(path.name.replace("prefix", "stamps"))
    records = replay(args.controls, monitored=args.readers)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        with path.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(path.name, sha256(raw).hexdigest())
