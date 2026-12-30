"""Two full-stock surroundings for the same finite Level 202 observations."""

from dataclasses import replace
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LAB = HERE.parents[2] / "collective_current/two_remaining"
window = run_path(str(LAB / "gap_region.py"))
grid = window["grid"]
sites = set(run_path(str(HERE / "launch_panel.py"))["offsets"])
pairs = ((33358336, 32674326), (32674318, 32674404))
moves = [(0, 0), *pairs, *((v, u) for u, v in pairs)]
seeds = (83601, 83602)
FILE = HERE / "paired_window.json.gz"
SECOND = HERE / "paired_later.json.gz"
alternatives = {33358336: 32674318, 32674318: 32674326, 32674404: 32674326}


def certify(radii, steps):
    dist = window["region"](32674326 // 2, max(radii))
    assert 3 < min(dist) and max(dist) < 4**12
    assert steps + max(dist[u // 2] for u in sites) < min(radii)
    for level in range(12, 203):
        assert not grid["protected"](level).intersection(dist)
    for h, d in dist.items():
        if d < max(radii):
            for k, v in enumerate(window["neighbours"](h)):
                assert v in dist
                w, back = grid["peer"]({}, 12, h, k)
                assert v == w and window["neighbours"](v)[back] == h
    return dist


def capture(seed, radius, reverse, dist, extend):
    from engine import Settlement

    prepare = run_path(str(LAB / "gap_cones.py"))["prepare_region"]
    bank, ix = prepare(seed, radius, dist)
    base = bank.a
    del bank
    addresses = {u: 2 * ix[u // 2] + u % 2 for u in sites}
    traces, settled = {}, {}
    for u, v in moves + (list(alternatives.items()) if extend else []):
        stock = base.stock.copy()
        if u:
            stock[addresses[u]] -= 1
            stock[addresses[v]] += 1
        trial = Settlement(replace(base, stock=stock)).advance(limit=84, reverse=reverse)
        assert not trial.settled
        key = f"{seed}/{u}/{v}"
        traces[key] = {s: trial.words(i).tobytes().hex() for s, i in addresses.items()}
        if extend:
            trial.advance(limit=72, reverse=reverse)
            assert not trial.settled
            full = {s: trial.words(i).tobytes().hex() for s, i in addresses.items()}
            traces[key] = [traces[key], full]
        trial.advance(reverse=reverse)
        assert trial.settled
        settled[key] = trial.fingerprint()
        print(key, radius, settled[key][:12], flush=True)
        del trial
    return traces, settled


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--extend"}:
        raise SystemExit("Enable assertions. Use --record to create the missing archive.")
    sys.path.insert(0, str(HERE.parents[3]))
    extend = "--extend" in sys.argv
    radii, steps, path = ((176, 182), 156, SECOND) if extend else ((100, 106), 84, FILE)
    dist = certify(radii, steps)
    results = {}
    for seed in seeds:
        data, inner = capture(seed, radii[0], False, dist, extend)
        other, outer = capture(seed, radii[1], True, dist, extend)
        assert data == other
        results[seed] = dict(traces=data, inner=inner, outer=outer)
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
