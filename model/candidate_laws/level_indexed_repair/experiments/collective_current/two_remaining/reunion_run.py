"""Replay a natural split and reunion with controlled replacement at three cuts."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
FILE = HERE / "reunion.json.gz"
SEED = 86103
X, A, Y, B, Z = 123598, 123595, 123597, 123608, 129330
TAPS = (
    ((A, 90), (Y, 110)),
    ((123610, 107), (X, 97)),
    ((Y, 114), (Y, 114)),
)
SETTINGS = {"ordinary": (0, ())}
for delay, name, taps in zip((0, 1, 4), ("early", "next", "late"), TAPS, strict=True):
    SETTINGS[name + "L"] = delay, taps[:1]
    if name != "late":
        SETTINGS[name + "R"] = delay, taps[1:]
    SETTINGS[name + "LR"] = delay, taps
sample = run_path(str(HERE / "moments_run.py"))
region = sample["region"]["region"]


def capture(radius, reverse, dist):
    from continuation import reserve, advance_reserved

    bank, ix = run_path(str(HERE / "gap_cones.py"))["prepare_region"](SEED, radius, dist)
    panel = {X, A, Y, B, Z, 123610, 123593, 123615}
    panel.update(v for u in list(panel) for v in region["contacts"](u))
    ids = {u: 2 * ix[u // 2] + u % 2 for u in sorted(panel)}
    steps = 0
    while bank.credit[ids[A]] < 90:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
        steps += 1
    assert steps == 77 and steps + 9 + max(dist[u // 2] for u in ids) < radius
    assert bank.credit[ids[Y]] == 110

    def snapshot(trial):
        return {str(u): trial.words(i).tobytes() for u, i in ids.items()}

    head = snapshot(bank)
    stamps, copies = {}, {}
    for key, (delay, taps) in SETTINGS.items():
        grant = [ids[u] for u, _ in taps]
        trial = reserve(bank, grant)
        cuts = []
        previous = head
        for offset in range(9):
            if offset == delay:
                assert all(trial.credit[ids[u]] == credit for u, credit in taps)
                advance_reserved(trial, grant, limit=1, reverse=reverse)
            else:
                trial.advance(limit=1, reverse=reverse)
            now = snapshot(trial)
            assert all(now[u].startswith(previous[u]) for u in head)
            cuts.append({u: now[u][len(previous[u]):].hex() for u in head})
            previous = now
        assert not trial.remaining
        copies[key] = cuts
        trial.advance(reverse=reverse)
        assert trial.settled
        stamps[key] = trial.fingerprint()
        print(radius, key, stamps[key][:12], flush=True)
        del trial
    return dict(head={u: w.hex() for u, w in head.items()}, copies=copies), stamps


def replay():
    certificate = sample["region"]["certificate"]()
    dist = region["region"](Y // 2, 98)
    assert all(certificate[h] < 144 for h in dist)
    first, inner = capture(96, False, dist)
    second, outer = capture(98, True, dist)
    assert first == second
    return json.dumps(dict(first, inner=inner, outer=outer),
                      sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = replay()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
