"""Read a local field coefficient from two pulses and test distinct initial shapes.

The reader uses only signed electric records and the receiver wiring. The
separate controls below generate those records from a scalar wave recurrence.
"""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

if __package__:
    from .measure import box, bounds, require
else:
    from measure import box, bounds, require


HERE = Path(__file__).resolve().parent
RAW = json.loads((HERE/"interior.json").read_bytes())
CYCLES = RAW["cycles"]
TAPS = RAW["taps"]


def readings(rows, error):
    """Return circulation and spatial difference at each receiver appointment."""
    result = []
    require(len(rows) >= 4, "Need a later comparison")
    for n, row in enumerate(rows):
        require(n == row["n"] and len(row["out"]) == len(TAPS), "Incomplete appointment")
        out, peer = ([Q(v) for v in row[k]] for k in ("out", "peer"))
        require(out == [-x for x in peer], "Disagreeing endpoints")
        sums = [sum(out[i-1] if i > 0 else peer[-i-1] for i in rim) for rim in CYCLES]
        center = sums[0]
        result.append((box(center, 6*error), box(6*center-sum(sums[1:]), 72*error)))
    return result


def temporal(trace, n):
    return 2*trace[n][0]-trace[n-1][0]-trace[n+1][0]


def decode(arms, error=Q(0)):
    require(error >= 0, "Negative uncertainty")
    first, second, *held = [readings(arm, error) for arm in arms]
    require(held, "Need an independent launch")
    u, lap = first[1]
    v, other = second[1]
    det = u*other-v*lap
    d, e = temporal(first, 1), temporal(second, 1)
    mu = (d*other-e*lap)/det
    a = (u*e-v*d)/det
    require(a.low > 0, "Unresolved propagation")
    tested = 0
    for i, trace in enumerate([first, second, *held]):
        for n in range(2 if i < 2 else 1, len(trace)-1):
            value, spatial = trace[n]
            residual = temporal(trace, n)-mu*value-a*spatial
            require(residual.low <= 0 <= residual.high, f"Inconsistent return {i}, {n+1}")
            tested += 1
    return {"a": bounds(a), "mu": bounds(mu), "held": tested}


def control_chart():
    """Build the scalar comparison from reciprocal contacts independently of the JS."""
    raw = (HERE/"../../row_04/phase-aperture.json").read_bytes()
    require(sha256(raw).hexdigest() == RAW["camera_sha256"], "Wrong camera")
    data = json.loads(raw)
    g = {p: set() for p, _ in data["sites"]}
    for a, b, rank, *_ in data["gateways"]:
        if rank is not None:
            g[a].add(b)
            g[b].add(a)
    # Trace two three-hop routes from each minimal origin to opposite vertices.
    faces = set()
    for origin in g:
        paths = {}
        for a in g[origin]:
            for b in g[a]-{origin}:
                for c in g[b]-{a, origin}:
                    if min(a, b, c) > origin:
                        paths.setdefault(c, []).append((a, b))
        for c, pairs in paths.items():
            for a, b in pairs:
                for f, e in pairs:
                    if a < f and len({a, b, f, e}) == 4:
                        faces.add((origin, a, b, c, e, f))
    require(len(faces) == 188, "Unrecognized chart")
    incidence = {}
    for i, face in enumerate(sorted(faces)):
        for u, v in zip(face, face[1:]+face[:1], strict=True):
            incidence.setdefault((min(u, v), max(u, v)), []).append((i, 1 if u < v else -1))
    taps = [incidence[t["from"], t["to"]] for t in TAPS]
    sources = []
    for rim in CYCLES:
        signs = [{(j, s if index > 0 else -s) for j, s in taps[abs(index)-1]} for index in rim]
        (source,) = set.intersection(*signs)
        sources.append(source)
    require([i for i, _ in sources] == RAW["ids"], "Incorrect rim calibration")
    return incidence, taps, sources


def control(chart, h, mu, launch):
    """Apply (2−mu)I−h² CᵀC to a scalar, then report both signs of C times it."""
    incidence, taps, sources = chart
    before, now = [Q(0)]*188, [Q(0)]*188
    for j, (i, sign) in enumerate(sources):
        now[i] = sign*h*launch[min(j, 1)]
    records = []
    for n in range(9):
        out = [sum(s*before[i] for i, s in col) for col in taps]
        records.append(dict(n=n, out=list(map(str, out)), peer=[str(-v) for v in out]))
        after = [(2-mu)*x-y for x, y in zip(now, before, strict=True)]
        for col in incidence.values():
            electric = sum(s*now[i] for i, s in col)
            for i, s in col:
                after[i] -= h*h*s*electric
        before, now = now, after
    return records


def verify():
    chart = control_chart()
    for arm in ("native", "changed"):
        trial = RAW[arm]
        h = Q(trial["h"])
        signals = [a["records"] for a in trial["arms"]]
        for a in trial["arms"]:
            require(control(chart, h, 0, a["launch"]) == a["records"], "Electric replay mismatch")
        exact = decode(signals)
        require(exact["mu"] == [0, 0] and exact["a"] == bounds(box(h*h)), "Native mismatch")
        print(arm, exact, "with 1e-6 absolute errors", decode(signals, Q(1, 10**6)))
    planted = [control(chart, Q(1, 3), Q(1, 9), a["launch"]) for a in RAW["native"]["arms"]]
    result = decode(planted)
    require(result["mu"] == bounds(box(Q(1, 9))), "Missed positive control")
    print("positive control", result, "with 1e-6 absolute errors", decode(planted, Q(1, 10**6)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="JSON list of pulse traces on the same 30 pairs")
    parser.add_argument("--error", type=Q, default=Q(0), help="Maximum absolute error on each read")
    args = parser.parse_args()
    if args.input:
        print(json.dumps(decode(json.loads(args.input.read_bytes()), args.error)))
    else:
        verify()
