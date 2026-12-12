"""Exact detector catalogue for one and two closed face supports at Level 202."""

import argparse
from collections import Counter
from fractions import Fraction
import json
import math
from pathlib import Path
import subprocess
import sys
from hashlib import sha256

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent / "free_modes")]
from replay import PIN, RUN, RELEASE, inputs, check, digest, record, require  # noqa: E402
from census import arrays  # noqa: E402
from preparations import witness  # noqa: E402

ENGINE = "f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e"


class Chart:
    def __init__(self, folder, work, meta):
        self.seed = meta["seed"]
        self.keys, self.peer, self.rev, self.ports, self.rows, self.core, self.e = (
            arrays(folder, meta["owners"])
        )

        def read(name, dtype="<u4"):
            return np.memmap(work / name, mode="r", dtype=dtype)

        self.face, self.K, self.start, self.depth = map(
            read, ["face", "corners", "start", "depth"]
        )
        self.curl = read("curl", "<i4")
        self.arcs = read("arcs").reshape(-1, 2)

    def edges(self, a):
        return self.arcs[self.start[a] : self.start[a + 1]].tolist()

    def endpoints(self, d):
        x, s = divmod(d, 3)
        y, t = int(self.peer[x, s]), int(self.rev[x, s])
        require(
            self.peer[y, t] == x
            and self.rev[y, t] == s
            and self.core[x]
            and self.core[y],
            "Partner",
        )
        e = int(self.e[x, s])
        require(e == -int(self.e[y, t]) and abs(e) in (0, 3), "Primary")
        return [
            int(self.keys[x]),
            s,
            int(self.ports[x, s]),
            int(self.keys[y]),
            t,
            int(self.ports[y, t]),
            e,
        ]

    def example(self, d):
        x, s = divmod(d, 3)
        a, b = map(
            int,
            [self.face[d], self.face[3 * int(self.peer[x, s]) + int(self.rev[x, s])]],
        )
        turns = [int(self.curl[v]) for v in [a, b]]
        K = [int(self.K[v]) for v in [a, b]]
        diff = -Fraction(2, 3) * (Fraction(turns[0], K[0]) - Fraction(turns[1], K[1]))
        return dict(
            edge=self.endpoints(d),
            faces=[a, b],
            turns=turns,
            corners=K,
            first_increment=str(diff),
            rounds=int(min(self.depth[a], self.depth[b])),
        )

    def pair(self, a, b):
        ka, kb = int(self.K[a]), int(self.K[b])
        g = math.gcd(ka, kb)
        u = [kb // g, -ka // g]
        hood = [a, b] + sorted({v for f in (a, b) for v, d in self.edges(f)} - {a, b})
        require(0 not in hood, "Uncertain neighbour")
        m = sum(v == b for v, d in self.edges(a))
        lam = Fraction(6 * (len(self.edges(a)) * kb + m * ka), ka * kb)
        require(lam in (6, 7), "New eigenvalue, check dataset")
        # Compare L u on and off support, with full multiplicities.
        index = {f: i for i, f in enumerate(hood)}
        corners = [int(self.K[f]) for f in hood]
        left, right, e = [], [], []
        support = []
        sources = []
        balance = Counter()
        for i, f in enumerate(hood):
            for v, d in self.edges(f):
                j = index.get(v, -1)
                if 0 <= j < i:
                    continue
                x, s = divmod(d, 3)
                left.append(i)
                right.append(j)
                e.append(int(self.e[x, s]))
                if i >= 2:
                    continue
                coeff = u[i] - (u[j] if j in (0, 1) else 0)
                balance[i] += coeff
                balance[j] -= coeff
                edge = self.endpoints(d)
                strict = int(self.rows[x, 4 + s]) >> 4
                require(
                    strict in (0, 1) and (strict or not edge[-1]), "Unenrolled or quiet"
                )
                support.append([*edge, coeff, strict])
                if strict:
                    aa, bb = edge[0], edge[3]
                    sign = 1 if aa < bb else -1
                    sources.append(
                        dict(
                            owners=sorted([aa, bb]),
                            before=int(
                                self.e[x if sign == 1 else int(self.peer[x, s]), 5]
                            ),
                            archived=sign * edge[-1],
                            coefficient=sign * coeff,
                        )
                    )
                    sources[-1]["nonzero"] = 3 if sources[-1]["before"] == -3 else -3
        for i, k in enumerate(corners):
            require(6 * balance[i] == lam * k * (u[i] if i < 2 else 0), "Residual")
        x0 = sum(r[6] * r[7] for r in support)
        require(
            x0 == u[0] * int(self.curl[a]) + u[1] * int(self.curl[b]),
            "Independent turn",
        )
        # The actual seed must realize each local alternative, including exact zero.
        shots = witness(self.seed, sources)
        values = {}
        for shot, n in shots.items():
            val = sum(
                src["coefficient"] * z for src, z in zip(sources, shot, strict=True)
            )
            values.setdefault(val, n)
        require(x0 in values and 0 in values, "Missing projected shot")
        row = [a, b, int(lam), m, ka, kb, x0, sorted(values.items()), support]
        return row, dict(
            left=left,
            right=right,
            corners=corners,
            e=e,
            u=u,
            x=x0,
            **{"lambda": int(lam)},
        )


def summarize(rows):
    # Non-orthogonal overlapping supports have equal lambda. Transitive
    # closure follows by forming a combination cancelling the common face.
    groups = {}
    for a, b, *_ in rows:
        g = groups.get(a, {a}) | groups.get(b, {b})
        for i in g:
            groups[i] = g
    cliques = set(tuple(sorted(g)) for g in groups.values())
    require(
        sum(math.comb(len(g), 2) for g in cliques) == len(rows), "Incomplete clique"
    )
    table = {}
    for lam in sorted({r[2] for r in rows}):
        part = [r for r in rows if r[2] == lam]
        sets = {tuple(sorted(groups[r[0]])) for r in part}
        table[str(lam)] = dict(
            pairs=len(part),
            directions=sum(len(g) - 1 for g in sets),
            nonzero=sum(bool(r[6]) for r in part),
            variable=sum(len(r[7]) > 1 for r in part),
            shared=dict(sorted(Counter(str(r[3]) for r in part).items())),
            components_by_size=dict(sorted(Counter(str(len(g)) for g in sets).items())),
            distinct_sharp_values=dict(
                sorted(Counter(str(len(r[7])) for r in part).items())
            ),
        )
    require(
        sum(sum(v["components_by_size"].values()) for v in table.values())
        == len(cliques),
        "Mixed eigenvalues",
    )
    return table


def finish(folder, work, meta, engine, mesh, meas, panel, verify):
    census = json.loads((HERE.parent / "observer-census.json").read_text())
    require(
        census["manifest_sha256"] == PIN
        and mesh["reporting"] == census["reporting"]
        and mesh["enrolled_internal"]
        == census["primary"]["quiet"] + census["primary"]["strict"],
        "Reporting",
    )
    require(
        mesh["closed_merged_faces"]
        == mesh["core_component_seams"] - mesh["connected_inside"] + 1,
        "Interior Euler check",
    )
    require(
        panel
        == dict(
            listeners=meas["panel_rank"],
            roots=meas["blocks"],
            aligned=meas["nonbridge_measured"],
            changed=meas["first_changes"],
            from_zero=meas["first_changes_on_zero"],
            bridges=mesh["confirmed_bridges"],
            unresolved=mesh["uncertified_sides_seams"],
        ),
        "Endpoint recount",
    )
    require(
        panel["aligned"] + panel["bridges"] + panel["unresolved"]
        == mesh["core_component_seams"],
        "Contact split",
    )
    chart = Chart(folder, work, meta)
    examples = {
        label: chart.example(int(d))
        for label, d in (
            line.split() for line in (work / "examples.tsv").read_text().splitlines()
        )
    }
    rows, tests = zip(
        *(
            chart.pair(*map(int, line.split()))
            for line in (work / "pairs.tsv").read_text().splitlines()
        ),
        strict=True,
    )
    require(
        len(rows) == meas["pairs"] == len(set((r[0], r[1]) for r in rows)), "Pair count"
    )
    require(digest(engine) == ENGINE, "Changed Collider field engine")
    control = json.loads(
        subprocess.check_output(
            ["node", HERE / "detector.mjs", engine], input=json.dumps(tests).encode()
        )
    )
    raw = (
        "[\n"
        + ",\n".join(json.dumps(row, separators=(",", ":")) for row in rows)
        + "\n]\n"
    )
    path = HERE / "pairs.json"
    if verify:
        require(path.read_text() == raw, "Table changed")
    else:
        path.write_text(raw)
    hist = np.loadtxt(work / "rings.tsv", dtype=np.int64)
    rings = {
        str(i): list(map(int, hist[hist[:, 0] >= i, 1:].sum(axis=0)))
        for i in (1, 2, 4, 16, 32, 100, 256, 512, 1024, 1500, meas["max_depth"])
    }
    require(rings["1"] == [panel["aligned"], panel["changed"]], "Distance coverage")
    data = dict(
        schema="oph.observer-census.free-field.v1",
        run=RUN,
        release=RELEASE,
        manifest_sha256=PIN,
        engine_sha256=ENGINE,
        pairs_sha256=sha256(raw.encode()).hexdigest(),
        mesh=mesh,
        measurement=meas,
        endpoint_audit=panel,
        examples=examples,
        rounds_at_least=rings,
        frequencies=summarize(rows),
        controls=control,
        pair_columns=[
            "a",
            "b",
            "lambda",
            "shared",
            "corners_a",
            "corners_b",
            "projection",
            "value_and_first_shot",
            "seams",
        ],
        seam_columns=[
            "from",
            "slot",
            "port",
            "to",
            "reverse_slot",
            "reverse_port",
            "opening",
            "coefficient",
            "strict",
        ],
    )
    record(HERE / "spectrum.json", data, verify)
    print(data["frequencies"], control, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs(parser)
    parser.add_argument(
        "--collider", type=Path, default=HERE.parents[6] / "large-defect-collider"
    )
    args = parser.parse_args()
    folder = args.material or args.archive / RUN / "material"
    meta = check(args.archive, folder)
    require(sys.byteorder == "little", "Little-endian data required")
    spec = json.loads((folder / "electric-summary.json").read_text())
    require(
        spec["seed"] == meta["seed"]
        and spec["shot"] == 0
        and spec["charge_thirds"] == [0, 1, 1, 1, 0, -3, -3],
        "Calibration",
    )
    geo = json.loads((folder / "geometry.json").read_text())
    require(
        geo["level"] == 202
        and int(geo["center"]) - int(geo["address_base"]) == 1597151118,
        "Observer",
    )
    work = args.scratch.resolve()
    work.mkdir(exist_ok=True, parents=True)

    def run(name, *args):
        exe = work / (name + ".bin")
        subprocess.run(
            ["c++", "-O3", "-std=c++17", HERE / (name + ".cpp"), "-o", exe], check=True
        )
        return json.loads(
            subprocess.check_output(
                [exe, folder, work, str(meta["owners"]), *map(str, args)]
            )
        )

    mesh = run("mesh", geo["center_index"])
    faces = mesh["closed_merged_faces"]
    meas = run("measure", faces, mesh["arcs"])
    panel = run("panel", faces)
    finish(
        folder,
        work,
        meta,
        args.collider / "docs/LSS/sphere-field.js",
        mesh,
        meas,
        panel,
        args.verify,
    )


if __name__ == "__main__":
    main()
