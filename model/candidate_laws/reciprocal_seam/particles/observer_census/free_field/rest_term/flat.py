"""Separate a rest term from neighbour differences independently on each face."""

import argparse
from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from replay import ARCHIVE, PIN, RELEASE, RUN, digest, record, require  # noqa: E402

# Return only rational seam readings. Each retained central seam has left=0.
ACQUIRE = """
import fs from 'node:fs';
import {pathToFileURL} from 'node:url';
const {SphereField}=await import(pathToFileURL(process.argv[1]));
const charts=JSON.parse(fs.readFileSync(0,'utf8'));
const results=charts.map(({corners,edges,pulses})=>{
  const left=edges.map(t=>t[0]),right=edges.map(t=>t[1]);
  const chart={corners,faces:corners.length,left,right};
  return pulses.map(b=>{
    const f=new SphereField(chart).load([],b.map(([n,d])=>({n:BigInt(n),d:BigInt(d)})));
    const read=(all=false)=>left.flatMap((x,i)=>{
      if(!all && x!==0)return [];
      const y=f.seam(i);
      return [y.n+'/'+y.d];
    });
    const start=read(); f.step(); const middle=read(true); f.step();
    return [start,middle,read()];
  });
});
process.stdout.write(JSON.stringify(results));
"""


def star(patch, center):
    ids, k = patch["ids"], patch["corners"]
    links = [
        (x, y) for x, y in zip(patch["left"], patch["right"], strict=True) if x != y
    ]
    near = {y if x == center else x for x, y in links if center in (x, y)}
    require(near and -1 not in near, "Unresolved centre")
    nodes = [center, *sorted(near, key=ids.__getitem__)]
    index = {f: i for i, f in enumerate(nodes)}
    # Keep every boundary side in the degree, even if the far face is omitted.
    edges = []
    for x, y, tap in zip(patch["left"], patch["right"], patch["taps"], strict=True):
        i, j = index.get(x, -1), index.get(y, -1)
        if i == j:
            continue
        if j < 0 or 0 <= i < j:
            edges.append(((i, j), tap[:6]))
        else:
            edges.append(((j, i), tap[3:6] + tap[:3]))
    require(any(j < 0 for (i, j), _ in edges), "No exit from star")
    sides, taps = zip(*sorted(edges), strict=True)
    # Signed edge weights sum to zero at each owner of each retained face.
    closed = Counter()
    for (i, j), t in zip(sides, taps, strict=True):
        for f, sign in ((i, 1), (j, -1)):
            if f >= 0:
                closed[f, t[0]] += sign
                closed[f, t[3]] -= sign
    require(not any(closed.values()), "Unclosed observer sum")
    return [ids[f] for f in nodes], [k[f] for f in nodes], sides, taps


def pulses(corners, edges):
    # Solve the positive definite principal block of L times p = A 1.
    n = len(corners)
    m = [[Q(0)] * n + [Q(k, 6)] for k in corners]
    for i, j in edges:
        m[i][i] += 1
        if j >= 0:
            m[j][j] += 1
            m[i][j] -= 1
            m[j][i] -= 1
    for i in range(n):
        d = m[i][i]
        require(d > 0, "Nonpositive pivot")
        m[i] = [v / d for v in m[i]]
        for j in range(n):
            if i != j and (r := m[j][i]):
                m[j] = [x - r * y for x, y in zip(m[j], m[i], strict=True)]
    # B₀ = 3p, as the kick convention uses h = 1/3.
    return [[3 * r[-1] for r in m], [Q(3)] * n, [Q(3)] + [Q(0)] * (n - 1)]


def acquire(engine, stars):
    charts = []
    for _, k, links, _ in stars:
        charts.append(
            dict(
                corners=k,
                edges=links,
                pulses=[
                    [[str(v.numerator), str(v.denominator)] for v in b]
                    for b in pulses(k, links)
                ],
            )
        )
    raw = subprocess.check_output(
        ["node", "--input-type=module", "-e", ACQUIRE, engine],
        input=json.dumps(charts).encode(),
    )
    return json.loads(raw)


def turned(k, edges, signals):
    t = [Q(0)] * len(k)
    for (i, j), v in zip(edges, signals, strict=True):
        t[i] += v
        if j >= 0:
            t[j] -= v
    return t


def altered(k, edges, b, a, mu):
    # Independent scalar alternative. At 2 only center seams are queried.
    p = [v / 3 for v in b]
    middle = [p[i] - (p[j] if j >= 0 else 0) for i, j in edges]
    t = turned(k, edges, middle)
    second = [(2 - mu) * v - a * 6 * w / d for v, w, d in zip(p, t, k, strict=True)]
    stop = [second[0] - second[j] for i, j in edges if i == 0]
    return [[Q(0)] * len(stop), middle, stop]


def decode(k, edges, samples):
    rows = []
    for first, middle, last in samples:
        require(
            len(first) == len(last) == sum(i == 0 for i, j in edges), "Incomplete trace"
        )
        t = turned(k, edges, map(Q, middle))
        density = [6 * v / d for v, d in zip(t, k, strict=True)]
        s = sum(density[0] - density[j] for i, j in edges if i == 0)
        start, stop = sum(map(Q, first)), sum(map(Q, last))
        require(start == 0, "Blank")
        rows.append((t[0], s, 2 * t[0] - start - stop))
        if len(rows) == 1:
            require(all(v == 1 for v in density), "A neighbour is not flat")
    (t, s, d), (u, w, y), (v, r, z) = rows
    require(
        s == u == 0 and t > 0 and w < 0 and v > 0 and r > 0, "Degenerate calibration"
    )
    mu, a = d / t, y / w
    require(z == a * r + mu * v, "Held third pulse")
    return a, mu, rows


def run(archive, collider):
    require(digest(archive / RUN / "manifest.json") == PIN, "Run")
    engine = collider / "docs/LSS/sphere-field.js"
    spec = json.loads((HERE.parent / "spectrum.json").read_bytes())
    require(
        spec["manifest_sha256"] == PIN and digest(engine) == spec["engine_sha256"],
        "Engine",
    )
    require(
        digest(engine.with_name("electric-field.js"))
        == "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6",
        "Rational reader",
    )
    pairs = HERE.parent / "pairs.json"
    require(digest(pairs) == spec["pairs_sha256"], "Pairs")
    lookup = {(r[0], r[1]): r for r in json.loads(pairs.read_bytes())}
    raw = gzip.decompress((HERE / "patches.json.gz").read_bytes())
    faces = {}
    for patch in json.loads(raw):
        key = tuple(patch["ids"][:2])
        pair = lookup.pop(key)
        require(patch["corners"][:2] == pair[4:6], "Area")
        for i, f in enumerate(key):
            data = (pair[2], star(patch, i))
            require(faces.setdefault(f, data) == data, "Inconsistent repeated face")
    require(not lookup, "Incomplete sweep")
    obs = acquire(engine, [v for _, v in faces.values()])
    summary, unweighted = Counter(), {}
    evidence = sha256()
    examples = {}
    for (f, (lam, (ids, k, edges, taps))), traces in zip(
        faces.items(), obs, strict=True
    ):
        a, mu, rows = decode(k, edges, traces)
        require((a, mu) == (Q(1, 9), 0), "Unexpected field law")
        # Hold the solved speed and forget all area factors. This gives an
        # apparent local residual on precisely the same measured records.
        turns = turned(k, edges, map(Q, traces[0][1]))
        wrong = sum(turns[0] - turns[j] for i, j in edges if i == 0)
        unweighted[f] = (rows[0][2] - a * wrong) / turns[0]
        alt, plant = Q(lam - 1, 9 * lam), Q(1, 9)
        changed = [altered(k, edges, b, alt, plant) for b in pulses(k, edges)]
        ap, mp, control = decode(k, edges, changed)
        require(
            (ap, mp) == (alt, plant) and lam * a + mu == lam * ap + mp,
            "Positive control",
        )
        evidence.update(json.dumps([f, traces], separators=(",", ":")).encode() + b"\n")
        summary[str(lam), str(k[0])] += 1
        cases = [f"lambda{lam}_corners{k[0]}"]
        if f == 38077:
            cases.append("38077")
        for s in cases:
            if s not in examples:
                examples[s] = dict(
                    ids=ids,
                    corners=k,
                    edges=edges,
                    taps=taps,
                    flat_records=traces[0],
                    alias_a=str(alt),
                    wrong_mu=str(unweighted[f]),
                    B0_flat=list(map(str, pulses(k, edges)[0])),
                    collider=[[str(q) for q in row] for row in rows],
                    control=[[str(q) for q in row] for row in control],
                )
    return dict(
        schema="oph.free-field.flat.v1",
        run=RUN,
        release=RELEASE,
        manifest_sha256=PIN,
        patches_json_sha256=sha256(raw).hexdigest(),
        engine_sha256=digest(engine),
        records_sha256=evidence.hexdigest(),
        faces=len(faces),
        collider_trials=3 * len(faces),
        held_checks=len(faces),
        omitted_area=dict(
            positive=sum(v > 0 for v in unweighted.values()),
            negative=sum(v < 0 for v in unweighted.values()),
            zero=sum(v == 0 for v in unweighted.values()),
            minimum=str(min(unweighted.values())),
            maximum=str(max(unweighted.values())),
        ),
        by_lambda_and_corners={",".join(k): v for k, v in summary.items()},
        a="1/9",
        mu="0",
        planted_mu="1/9",
        planted_recovered=len(faces),
        examples=examples,
        columns=["t1", "S", "D"],
        tap_columns=["owner", "slot", "port", "peer", "reverse_slot", "reverse_port"],
        trials=["flat", "uniform", "center"],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument(
        "--collider", type=Path, default=HERE.parents[7] / "large-defect-collider"
    )
    parser.add_argument("--verify", action="store_true")
    opt = parser.parse_args()
    data = run(opt.archive, opt.collider)
    record(HERE / "flat.json", data, opt.verify)
    print(
        data["faces"],
        "distinct faces,",
        data["collider_trials"],
        "Collider launches and",
        data["planted_recovered"],
        "positive controls.",
    )
