"""Intervene on ordinary paired gaps by funding one, both or neither arm."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
FILE = HERE / "crossing.json.gz"
CASES = {
    # Y, D, E, Z, final local credits of D and E, trigger at Y, start at Z
    83402: (123609, 123596, 123614, 123586, 132, 137, 139, 141),
    83405: (123609, 123596, 123614, 123586, 140, 144, 147, 150),
    83403: (130279, 130276, 130272, 130274, 109, 107, 111, 111),
}
SETTINGS = ("none", "D", "E", "DE", "Y", "YY")
region = run_path(str(HERE / "gap_region.py"))
physical = run_path(str(HERE / "joint_sphere.py"))


def capture(seed, radius, reverse, common):
    from continuation import reserve, advance_reserved

    y, d, e, z, cd, ce, cy, cz = CASES[seed]
    dist = region["region"](y // 2, 114)
    assert all(common[h] < 144 for h in dist)
    panel = [y, d, e, z] + [v for v in region["contacts"](z) if v != y]
    bank, ix = run_path(str(HERE / "gap_cones.py"))["prepare_region"](seed, radius, dist)
    ids = {u: 2 * ix[u // 2] + u % 2 for u in panel}
    stations = dict(D=ids[d], E=ids[e], Y=ids[y])

    def words(run):
        return {str(u): run.words(ids[u]).tobytes().hex() for u in panel}

    steps = 0
    while bank.credit[ids[d]] < cd:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
        steps += 1
    assert [int(bank.credit[ids[u]]) for u in (d, e, y, z)] == [cd, ce, cy - 1, cz]
    assert steps + 5 + max(dist[h // 2] for h in panel) < radius
    head = words(bank)
    copies, stamps = {}, {}
    for key in SETTINGS:
        sites = [stations[name] for name in key] if key != "none" else []
        run = reserve(bank, sites)
        if key.startswith("Y"):
            run.advance(limit=1, reverse=reverse)
            assert run.credit[ids[y]] == cy
            advance_reserved(run, sites, limit=4, reverse=reverse)
        else:
            advance_reserved(run, sites, limit=5, reverse=reverse)
        assert not run.remaining
        recent = words(run)
        assert all(recent[u].startswith(prefix) for u, prefix in head.items())
        copies[key] = {u: recent[u][len(prefix):] for u, prefix in head.items()}
        run.advance(reverse=reverse)
        assert run.settled
        stamps[key] = run.fingerprint()
        print(seed, radius, key, stamps[key][:12], flush=True)
        del run
    return dict(head=head, copies=copies, limit=steps + 5), stamps


def replay():
    common = physical["certificate"]()
    data = {}
    for seed in CASES:
        left, first = capture(seed, 110, False, common)
        right, second = capture(seed, 114, True, common)
        assert left == right
        data[seed] = dict(left, inner=first, outer=second)
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Run without options to verify both exteriors.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = replay()
    print(sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
