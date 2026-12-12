"""Matched formation contrasts on five native Level 202 apertures."""
import argparse
from fractions import Fraction
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
BALANCE = HERE.parent / "catalogue_balance"
SPEC = spec_from_file_location("anchor_archive", BALANCE / "listeners.py")
archive = module_from_spec(SPEC)
SPEC.loader.exec_module(archive)
require = archive.require
ROUTE = "b10a7621e0b72d3d26971c92895761708a09bdb2244f472bceb2cbb36142a8f8"


def aperture(get, case):
    a, h = case["rows"][:2]
    require([get(i)[0] for i in [a, h]] == case["offsets"][:2], "Wrong aperture")

    def mate(x):
        i, s = x
        j, t = get(i)[1][s], get(i)[3][s]
        require(get(j)[1][t] == i and get(j)[3][t] == s, "Reciprocity")
        enrolled = (get(i)[4][7] >> s) & (get(j)[4][7] >> t) & 1
        require(status(x) == status((j, t)) and status(x) in (0, 1, 3)
                and enrolled == (status(x) != 3), "Service mismatch")
        return j, t

    def status(x):
        i, s = x
        return get(i)[4][4+s] >> 4

    def rim(x):
        todo, seen = [x], set()
        while todo:
            first = d = todo.pop()
            if d in seen:
                continue
            length = 0
            while True:
                require(d not in seen, "Nonclosing orbit")
                seen.add(d)
                j, t = mate(d)
                if status(d) == 3:
                    todo.append((j, t))
                d = j, (t+1) % 3
                length += 1
                if d == first:
                    break
            require(length in (5, 6), "Corner count")
        return seen

    x = a, get(a)[1].index(h)
    y = mate(x)
    load = get(a)[4][0]
    delta = get(a)[5][x[1]]
    require(status(x) == 1 and get(h)[5][y[1]] == -delta, "Formation")
    require(load in (0, 2) and get(h)[4][0] == 2-load, "Initial loads")
    require(get(a)[4][1] == get(h)[4][1] == 1, "Final loads")
    require((get(a)[5][6], get(h)[5][6]) == (-3, 0), "Final charges")
    require(delta == case["birthThirds"] == -3+3*(load//2), "Charge change")
    f, g = rim(x), rim(y)
    require(f.isdisjoint(g), "Single-sided link")
    # Linear difference from no write at fixed incoming field, one free step.
    # A link on just one rim, read with that rim's orientation.
    tap, sign, count = next((d, t, len(side)) for side, t in ((f, 1), (g, -1))
                            for d in sorted(side) if status(d) == 0 and mate(d) not in f | g
                            and {d[0], mate(d)[0]}.isdisjoint({a, h}))
    inc = -Fraction(2*delta*sign, 3*count)
    central = delta - Fraction(2*delta, 3*len(f)) - Fraction(2*delta, 3*len(g))
    # Retain all active edges of both changed faces. Every exterior face
    # has zero magnetic difference at the first kick.
    side = {d: j for j, face in enumerate((f, g)) for d in face if status(d) != 3}
    edges = [x, tap]
    for d in sorted(side):
        if d not in edges and mate(d) not in edges:
            edges.append(d)
    chart = dict(faces=2, corners=[len(f), len(g)], left=[side[d] for d in edges],
                 right=[side.get(mate(d), -1) for d in edges])
    return chart, dict(id=case["id"], endpoints=case["offsets"][:2], openingLoad=load,
                changeThirds=delta, Q=delta**2, corners=[len(f), len(g)],
                tap=[get(i)[0] for i, _ in (tap, mate(tap))],
                tapSide=sign, tapChange=str(inc), sourceChange=str(central))


def run(base):
    receipt = json.loads(archive.checked((BALANCE / "route.json").read_bytes(), ROUTE))
    require(receipt["manifest"] == archive.MANIFEST, "Run mismatch")
    for name, sha in receipt["files"].items():
        archive.checked((base / name).read_bytes(), sha)
    block = json.loads(archive.checked(
        (base / "data/observer-directory/index.json").read_bytes(), archive.INDEX))["block"]
    engine = sha256()
    for name in ("sphere-field.js", "electric-field.js", "native-settlement.js",
                 "native-preparation.js", "whole-sphere.js", "sphere-frame.js",
                 "causal-set.js", "sphere-geometry.js", "engine/lss.wasm"):
        engine.update(name.encode() + b"\0" + (base / name).read_bytes())
    require(engine.hexdigest() == "42e4b0ffea1c43c65ebbee770873c1133e9518fd65a7cae56697bdb60a0a08c8",
            "Collider mismatch")
    rows, charts = [], []
    for case in receipt["selected"]:
        if case["sharpThirds"] == -3:
            archive.BLOCK = case["rows"][0] // block
            chart, row = aperture(archive.native(archive.ARCHIVE, base), case)
            charts.append([chart, row["openingLoad"]])
            rows.append(row)
    # Same opening (vacancy,double). Compare the negative single, the opposite
    # strict outcome, and moving the entire double across this seam on a copy.
    js = """
import {materialTerms, rational, showFraction} from './electric-field.js';
import {SphereField} from './sphere-field.js';
import {readFileSync} from 'node:fs';
const k = (await WebAssembly.instantiate(readFileSync('engine/lss.wasm'))).instance.exports;
const answer = {};
for (const op of ['repair','exchange','withhold']) {
  answer[op] = materialTerms(k,op,0,6).map(t=>[t.left,t.right,t.changeThirds,t.amplitudeHalves**2]);
}
const traces = JSON.parse(readFileSync(0,"utf8")).map(([chart, load]) => {
  const d = load === 0 ? answer.exchange[0][2] : materialTerms(k,"withhold",6,0)[0].changeThirds;
  const wave = new SphereField(chart);
  wave.kickSeam(0, rational(d));
  wave.step();
  return [wave.seam(0), wave.seam(1), wave.form()].map(x=>showFraction(x));
});
console.log(JSON.stringify([answer, traces]));
"""
    rivals, traces = json.loads(subprocess.check_output(
        ["node", "--input-type=module", "-e", js], cwd=base, text=True, input=json.dumps(charts)))
    for row, trace in zip(rows, traces, strict=True):
        require(trace == [row["sourceChange"], row["tapChange"], str(row["Q"])], "First step")
    require(sorted(rivals["repair"]) == [[4, 5, 0, 1]]*2 + [[5, 4, -3, 1]]*2
            and rivals["exchange"] == [[6, 0, -3, 4]]
            and rivals["withhold"] == [[0, 6, 0, 4]], "Detector alternatives")
    require(sorted(r["Q"] for r in rows) == [0, 0, 9, 9, 9], "Cohort")
    return dict(release=archive.RELEASE, run=archive.RUN, manifest=archive.MANIFEST,
                route=ROUTE, engine=engine.hexdigest(), apertures=rows, alternatives=rivals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(run(args.collider.resolve() / "docs/LSS"), indent=2) + "\n"
    if args.verify:
        require(output == (HERE / "field_anchor.json").read_text(), "Receipt mismatch")
    else:
        print(output, end="")
