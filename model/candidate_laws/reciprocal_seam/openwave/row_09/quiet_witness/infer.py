"""Recover sharp partner readings from disjoint receivers. Exact finite enumeration."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import gcd, lcm
from pathlib import Path
import gzip
import json
import subprocess
import sys

HERE = Path(__file__).resolve().parent
FIELD = HERE.parents[2] / "particles/observer_census/free_field"
LSS = HERE.parents[6] / "large-defect-collider/docs/LSS"
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r7904"
MANIFEST = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
    / RUN
    / "manifest.json"
)
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
PATCH = FIELD / "rest_term/patches.json.gz"
DOSSIERS = LSS / "data/observer-readings/dossiers.json"


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def acquire():
    spec = json.loads((FIELD / "spectrum.json").read_bytes())
    assert digest(MANIFEST) == spec["manifest_sha256"] == PIN
    assert (
        digest(PATCH)
        == "d54b1a7bab02b9399ef7565c875c5d4a51ed5c053f630a875e7ff4cf926a23ad"
    )
    assert (
        digest(DOSSIERS)
        == "e7ce36fa3bb2552e55bc8e930f3b1b76a2a3e3dfc852541b8354392b10ed8e6c"
    )
    assert digest(LSS / "sphere-field.js") == spec["engine_sha256"]
    assert (
        digest(LSS / "electric-field.js")
        == "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6"
    )
    d = json.loads(DOSSIERS.read_bytes())
    assert (d["release"], d["run"], d["manifest_sha256"]) == (RELEASE, RUN, PIN)
    rows = json.loads(gzip.decompress(PATCH.read_bytes()))
    observations = json.loads(
        subprocess.check_output(
            ["node", HERE / "receive.mjs", LSS / "sphere-field.js", PATCH]
        )
    )
    assert len(rows) == len(observations) == len(d["pairs"]) == 1189
    return rows, observations, d["pairs"]


def path(edges, receivers):
    queue = deque([(0, [])])
    visited = {0}
    while queue:
        face, steps = queue.popleft()
        if face == 1:
            return steps
        for i in sorted(receivers):
            u, v = edges[i]
            if face in (u, v) and (w := u + v - face) not in visited:
                visited.add(w)
                queue.append((w, steps + [(i, 1 if u == face else -1)]))
    return []


def infer(meta, readings, wide=False):
    """No opening or outcome file here. Every compared branch has the same guard pattern."""
    edges = list(zip(meta["left"], meta["right"], strict=True))
    taps = meta["taps"]
    ring = {0, 1} | {v for u, v in edges if u < 2}
    assert -1 not in ring and meta["complete"]
    if wide:
        ring = set(range(len(meta["ids"])))
    src = [
        i for i, (u, v) in enumerate(edges) if (u in ring or v in ring) and taps[i][8]
    ]
    targets = [i for i in src if edges[i][0] < 2]
    meters = [
        i
        for i, (u, v) in enumerate(edges)
        if u in ring and v in ring and not any(taps[i][6:8])
    ]
    assert set(meters) <= set(readings)
    assert all(meta["before"][i] in (0, -3) for i in src)
    k = meta["corners"]
    h = lcm(*(k[f] for f in ring))
    # In integer ticks the first change is t_v h/K_v - t_u h/K_u.
    observed = tuple(F(3 * h, 2) * readings[i] for i in meters)
    if not all(n.denominator == 1 for n in observed):
        raise ValueError("change outside calibration")
    observed = tuple(map(int, observed))
    groups = defaultdict(list)
    unsigned = defaultdict(list)
    projected = defaultdict(list)
    full = defaultdict(list)
    scale = gcd(k[0], k[1])
    count = 0
    for choice in product((0, -3), repeat=len(src)):
        t = [0] * len(k)
        outside = []
        for i, after in zip(src, choice, strict=True):
            u, v = edges[i]
            delta = after - meta["before"][i]
            t[u] += delta
            if v >= 0:
                t[v] -= delta
            else:
                outside.append(delta)
        z = {f: t[f] * (h // k[f]) for f in ring}
        y = tuple(z[edges[i][1]] - z[edges[i][0]] for i in meters)
        x = (t[0] * k[1] - t[1] * k[0]) // scale
        groups[y].append((choice, x))
        unsigned[tuple(map(abs, y))].append(choice)
        projected[x].append(choice)
        full[tuple(t + outside)].append(choice)
        count += 1
    if observed not in groups:
        raise ValueError("no compatible sharp opening")
    ok = groups[observed]
    xs = sorted({x for _, x in ok})
    route = path(edges, meters)
    if route:
        value = -F(3 * k[0] * k[1], 2 * scale) * sum(s * readings[i] for i, s in route)
        assert xs == [value]

    def unique(words, j):
        return len({w[j] for w in words}) == 1

    result = []
    for i in targets:
        j = src.index(i)
        possible = sorted({w[j] for w, _ in ok})
        signed = all(unique([w for w, _ in bucket], j) for bucket in groups.values())
        result.append(
            dict(
                i=i,
                possible=possible,
                always=signed,
                magnitude_only=unique(unsigned[tuple(map(abs, observed))], j),
                only_pair=unique([w for x in xs for w in projected[x]], j),
                always_all_turns=all(unique(bucket, j) for bucket in full.values()),
            )
        )
    return dict(
        route=route,
        targets=result,
        signal=xs,
        feasible=len(ok),
        total=count,
        menus=groups,
        observed=observed,
        sources=src,
        meters=meters,
        all_turns=full,
        ticks=h,
    )


def contact(tap):
    return tuple(sorted((tap[0], tap[3])))


def summary(inputs, wide):
    rows, observations, dossiers = inputs
    totals = Counter()
    ids = defaultdict(set)
    examples = {}
    ledger = []
    limits = []
    neutral = {}
    for p, obs in zip(rows, observations, strict=True):
        name = "-".join(map(str, p["ids"][:2]))
        if wide and not any(t[8] and i < 2 for i, t in zip(p["left"], p["taps"])):
            continue
        obs = {int(i): F(v) for i, v in obs.items()}
        inv = infer({k: v for k, v in p.items() if k != "e"}, obs, wide)
        # Only now open the archived signed results and the separate public ledger.
        rec = dossiers[name]["archive"]
        expected = tuple(p["before"][i] + p["e"][i] for i in inv["sources"])
        assert (expected, rec["opening"]) in inv["menus"][inv["observed"]]
        for i, t in enumerate(rec["seams"]):
            assert p["taps"][i][:6] == t[:6] and p["taps"][i][6:] == [
                t[13],
                t[14],
                t[8],
            ]
            assert p["before"][i] == t[11] and p["e"][i] == t[6]
        totals["pairs"] += 1
        totals["assignments"] += inv["total"]
        totals["nonzero"] += int(rec["opening"] != 0)
        totals["has_target"] += int(bool(inv["targets"]))
        totals["route_" + str(len(inv["route"]))] += 1
        totals["signed_contrast"] += int(len(inv["signal"]) == 1)
        totals["variable_projection"] += int(
            len(rec["seams"]) > 0 and len(dossiers[name]["comparison"]["histogram"]) > 1
        )
        if inv["route"]:
            limits.append(
                F(1, 3)
                * 2
                * gcd(*p["corners"][:2])
                / (2 * len(inv["route"]) * p["corners"][0] * p["corners"][1])
            )
        met = inv["meters"]
        st = inv["sources"]
        for t in inv["targets"]:
            i = t["i"]
            tag = contact(p["taps"][i])
            a, b = tag
            j = st.index(i)
            actual = expected[j]
            assert actual in t["possible"]
            zero = p["taps"][i][0 if actual == 0 else 3]
            assert neutral.setdefault(tag, zero) == zero
            ids["all"].add(tag)
            certain = len(t["possible"]) == 1
            if certain:
                ids["identified"].add(tag)
                ids["transfer" if p["e"][i] else "no_transfer"].add(tag)
            for key in ["always", "magnitude_only", "only_pair", "always_all_turns"]:
                if t[key]:
                    ids[key].add(tag)
            # Give an alternative on the whole chart if all face turns can be preserved.
            rivals = [w for w, x in inv["menus"][inv["observed"]] if w[j] != actual]
            assert bool(rivals) != certain
            twins = next(
                [w for w in bucket if w[j] != actual]
                for bucket in inv["all_turns"].values()
                if expected in bucket
            )
            if twins:
                ids["global_twin"].add(tag)
            # Exact smallest single meter margin against a charge reversal, nuisance draws free.
            candidates = [
                yy
                for yy, lst in inv["menus"].items()
                if any(w[j] != actual for w, x in lst)
            ]
            margins = [
                min(abs(yy[idx] - inv["observed"][idx]) for yy in candidates)
                for idx in range(len(met))
            ]
            if margins and max(margins):
                ids["one_meter"].add(tag)
                best = met[margins.index(max(margins))]
                t["best"] = [
                    best,
                    str(obs[best]),
                    str(F(max(margins), 3 * inv["ticks"])),
                ]
            for key, condition in [
                ("one", t.get("best") and p["e"][i]),
                ("twin", twins),
                ("extra", certain and not t["only_pair"]),
                ("sign", certain and not t["magnitude_only"]),
                ("unresolved", rivals and not twins),
            ]:
                if condition and key not in examples:
                    ex = dict(
                        pair=name,
                        target=p["taps"][i][:6],
                        neutral=zero,
                        meters=[[k, p["taps"][k][:6], str(obs[k])] for k in met],
                        route=inv["route"],
                        sources=[[k, p["taps"][k][:6], p["before"][k]] for k in st],
                        outcomes=expected,
                        decision=t,
                    )
                    if rivals:
                        ex["alternative"] = (twins or rivals)[0]
                    examples[key] = ex
            ledger.append(
                [
                    name,
                    i,
                    a,
                    b,
                    zero if certain else None,
                    t["always"],
                    t.get("best"),
                    bool(twins),
                ]
            )
    assert not (ids["global_twin"] & ids["identified"])
    totals["strict_mentions"] = len(ledger)
    return dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=PIN,
        patch_sha256=digest(PATCH),
        dossiers_sha256=digest(DOSSIERS),
        counts=dict(totals),
        strict_contacts={k: len(v) for k, v in ids.items()},
        path_sufficient_error_below=str(min(limits)),
        examples=examples,
        columns=[
            "faces",
            "index",
            "owner1",
            "owner2",
            "inferred neutral owner",
            "always",
            "one meter [index,reading,error below]",
            "same turns rival",
        ],
        rows=ledger,
    )


if __name__ == "__main__":
    data = acquire()
    result = summary(data, False)
    result["extended"] = summary(data, True)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n"
    path_out = HERE / "decisions.json"
    if "--write" in sys.argv:
        path_out.write_text(raw)
    assert path_out.read_text() == raw
    print(result["extended"]["counts"], result["extended"]["strict_contacts"])
    print(
        result["counts"],
        result["strict_contacts"],
        result["path_sufficient_error_below"],
    )
