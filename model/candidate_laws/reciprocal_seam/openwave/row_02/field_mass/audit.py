"""Recover the field coefficients and check the far record from the near record alone."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
RUN = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
CHART = "7bbcf703f38dd5a5d26556cb51a6966464fdfc934407ff25dc902d7dd3281bca"
PREFIX = "721f575707eeabaa77b584d0f07f20268af2e70bf63dafa6067157d87f544466"
# Face indices in the registered oriented chart. Only 6 supplies a drive.
SIDES = {0: {6, 24, 26}, 24: {0, 25, 26}, 25: {24}, 26: {0, 24}}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def checked(path, digest):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == digest, f"Checksum mismatch at {path}")
    return raw


def geometry(chart):
    initial = {}
    for u, v, e in chart["chart_edges_and_initial_outward_thirds"]:
        initial[u, v], initial[v, u] = e, -e
    rims = [set(zip(f, f[1:] + f[:1])) for f in chart["declared_faces_by_offset"]]
    for i, expected in SIDES.items():
        rim = rims[i]
        require(len(rim) == 6 and sum(initial[p] for p in rim) == 0, f"Start on {i}")
        peers = [j for j, other in enumerate(rims) if i != j
                 for u, v in rim if (v, u) in other]
        require(sorted(peers) == sorted(expected), f"Wrong facing contacts at {i}")
        require(all(not rim & other for j, other in enumerate(rims) if i != j),
                f"Unmatched orientation at {i}")
    near, far = chart["receivers_by_offset"]
    for (u, v), i in [(near[::-1], 6), (far, 0)]:
        require([j for j, rim in enumerate(rims) if (u, v) in rim or (v, u) in rim] == [i]
                and (u, v) in rims[i], f"Wrong exposed seam at {i}")


def increments(raw, last):
    """The numerator at appointment k has denominator 9**k in e/3 units."""
    near, far = [], []
    p = q = 0
    for k, line in enumerate(raw.splitlines()):
        sample = json.loads(line)
        u, v = [int(x, 16) for x in sample["outward_numerators_hex"]]
        require(sample["tick"] == k and [int(x, 16) for x in sample["peer_numerators_hex"]]
                == [-u, -v], f"Unpaired or out-of-order record at {k}")
        near.append(9*p-u)
        far.append(v-9*q)
        p, q = u, v
    require(len(near) == last + 1, "Incomplete record")
    require(near[:2] == [0, 0] and far[:3] == [0, 0, 0], "Nonquiet opening")
    return near, far


def infer(near, far):
    n, f = [[Fraction(x, 9**i) for i, x in enumerate(row[:7])] for row in (near, far)]
    require(n[2] and f[3], "No resolved first arrivals")
    a = f[3] / n[2]
    z3 = (f[4] - a*n[3]) / f[3]
    # Subtract the direct drive and the contribution of face 0 itself.
    echo = f[6] + f[4] - z3*f[5] - a*n[5]
    z2 = (echo / a**2 - 2*f[4]) / f[3] - z3 - 2*a
    b = a + z3 - z2
    return a, b, 2 - 3*(a+b) - z3


def predict(near, far, a, b, mu):
    """Propagate the four quiet faces. No far reading feeds the predictor."""
    # Use the archive denominator to avoid gcd reductions on long traces.
    gain = 9*a
    diag = {i: 9*(2 - len(s)*a - (6-len(s))*b - mu) for i, s in SIDES.items()}
    require(all(x.denominator == 1 for x in [gain, *diag.values()]), "Off archive scale")
    gain, diag = int(gain), {i: int(v) for i, v in diag.items()}
    prev = dict.fromkeys(SIDES, 0)
    curr = prev.copy()
    for k in range(1, len(near)-1):
        curr[6] = near[k]
        nxt = {i: diag[i]*curr[i] + gain*sum(curr[j] for j in s) - 81*prev[i]
               for i, s in SIDES.items()}
        require(nxt[0] == far[k+1], f"Far increment mismatch at {k+1}")
        prev, curr = curr, nxt


def audit(archive=None):
    directory = HERE if archive is None else archive / "face-field"
    if archive is not None:
        run = json.loads(checked(archive / "manifest.json", RUN))
        require((run["release"], run["run"]) == ("20261203-electric-seams-v1", "level202-r3000"),
                "Wrong release")
    chart = json.loads(checked(directory / "manifest.json", CHART))
    geometry(chart)
    digest = PREFIX if archive is None else chart["files"]["ticks.ndjson"]["sha256"]
    last = 12 if archive is None else chart["ticks"]
    near, far = increments(checked(directory / "ticks.ndjson", digest), last)
    a, b, mu = infer(near, far)
    predict(near, far, a, b, mu)
    require((a, b, mu) == (Fraction(1, 9), Fraction(1, 9), 0), "Different inverse")
    print(f"a={a}, b={b}, mu={mu}. {2*len(far)} reciprocal pairs checked. "
          f"All {last-6} far increments after appointment 6 match the driven prediction.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Path to the full level202-r3000 run")
    audit(parser.parse_args().archive)
