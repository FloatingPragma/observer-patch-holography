"""Linear reconstruction of arbitrary real strict currents from disjoint readers."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json
import subprocess

from model.candidate_laws.reciprocal_seam.openwave.row_01.catalogue_pairs.measure import (
    MANIFEST,
    RELEASE,
    RUN,
    check,
    load,
)

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PATCH = LAW / "particles/observer_census/free_field/rest_term/patches.json.gz"
RECEIVE = HERE.parents[1] / "row_09/quiet_witness/receive.mjs"
FIELD = LAW.parents[3] / "large-defect-collider/docs/LSS/sphere-field.js"


def chart():
    """Return only the geometry and participation flags to the measurement designer."""
    spec = json.loads((PATCH.parent.parent / "spectrum.json").read_bytes())
    check((spec["release"], spec["run"]) == (RELEASE, RUN), "run")
    for path, digest in (
        (LAW / "runs" / RUN / "manifest.json", MANIFEST),
        (FIELD, spec["engine_sha256"]),
        (RECEIVE, "97d659f5e1fe87e3fbe3f9de70efca00a85efacf0e3a345adb232d50962b5dd8"),
        (
            FIELD.with_name("electric-field.js"),
            "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6",
        ),
        (PATCH, "d54b1a7bab02b9399ef7565c875c5d4a51ed5c053f630a875e7ff4cf926a23ad"),
    ):
        check(sha256(path.read_bytes()).hexdigest() == digest, str(path))

    fields = ("ids", "complete", "left", "right", "taps", "corners")
    panels = [
        {k: p[k] for k in fields}
        for p in json.loads(gzip.decompress(PATCH.read_bytes()))
    ]
    return panels


def acquire():
    panels = chart()

    def listen(*args):
        return json.loads(
            subprocess.check_output(["node", RECEIVE, FIELD, PATCH, *args])
        )

    first = listen()
    follow = listen("later")
    second = [r["later"] for r in follow]
    check(len(first) == len(second) == len(panels) == 1189, "panel count")
    return panels, (first, second), follow


def add(dst, src, gain=1):
    """In-place sparse dst += gain * src, with exact cancellation."""
    for i, a in src.items():
        value = dst.get(i, 0) + a * gain
        if value:
            dst[i] = value
        else:
            dst.pop(i, None)
    return dst


def dot(a, b):
    return sum((v * b.get(i, 0) for i, v in a.items()), F(0))


class Span:
    """Each pivot retains a recipe in the original observer reports."""

    def __init__(self):
        self.rows = {}

    def reduce(self, target):
        todo, residual, recipe = target.copy(), {}, {}
        while todo:
            i = min(todo)
            if i not in self.rows:
                residual[i] = todo.pop(i)
            else:
                row, witness = self.rows[i]
                gain = todo[i]
                add(todo, row, -gain)
                add(recipe, witness, gain)
        return residual, recipe

    def insert(self, label, row):
        tail, used = self.reduce(row)
        if not tail:
            return False
        key = min(tail)
        scale = F(1) / tail[key]
        self.rows[key] = add({}, tail, scale), add({label: scale}, used, -scale)
        return True


def contact(t):
    return ((t[0], t[3]), 1) if t[0] < t[3] else ((t[3], t[0]), -1)


def operators(p):
    """The source coordinate is the outward impulse at the smaller address."""
    check(p["complete"], "incomplete patch")
    uv = list(zip(p["left"], p["right"], strict=True))
    core = {0, 1} | {v for u, v in uv if u < 2}
    check(-1 not in core and all(v >= 0 or u not in core for u, v in uv), "guard")
    targets, turns = set(), [{} for _ in p["ids"]]
    for (u, v), t in zip(uv, p["taps"], strict=True):
        if not t[8]:
            continue
        key, s = contact(t)
        add(turns[u], {key: s})
        if v >= 0:
            add(turns[v], {key: -s})
        if u < 2:
            targets.add(key)

    def slopes(curls):
        return [
            add({}, row, F(-2, 3 * k))
            for row, k in zip(curls, p["corners"], strict=True)
        ]

    def on_edges(z):
        return {i: add(z[u].copy(), z[v], -1) for i, (u, v) in enumerate(uv) if v >= 0}

    first = on_edges(slopes(turns))
    middle = [{} for _ in turns]
    for i, row in first.items():
        u, v = uv[i]
        add(middle[u], row)
        add(middle[v], row, -1)
    second = {
        i: add(row, first[i], 2)
        for i, row in on_edges(slopes(middle)).items()
        if uv[i][0] in core and uv[i][1] in core
    }
    return targets, turns, (first, second)


def bank(panels, signals):
    targets, columns, seen = set(), {}, {}
    evidence = [{}, {}]
    for j, p in enumerate(panels):
        local, turns, ops = operators(p)
        targets.update(local)
        for f, row in zip(p["ids"], turns, strict=True):
            check(row == seen.setdefault(f, row), "face charts")
        for t in p["taps"]:
            if t[8]:
                columns[contact(t)[0]] = None
        for n, maps in enumerate(ops):
            for i, weights in maps.items():
                tap = p["taps"][i]
                if tap[6] or tap[7]:
                    continue
                value = F(signals[n][j][str(i)])
                if weights:
                    evidence[n][j, n + 1, i] = weights, value
                else:
                    check(value == 0, "signal on a blind comparison")
    return sorted(targets), sorted(columns), seen, evidence


def reconstruct(targets, evidence):
    basis, measured, receipts = Span(), {}, []
    for group in evidence:
        for label, (row, reading) in group.items():
            measured[label] = reading
            if not basis.insert(label, row):
                check(
                    dot(basis.reduce(row)[1], measured) == reading,
                    "inconsistent listeners",
                )
        results = {i: basis.reduce({i: 1}) for i in targets}
        extra = Span()
        queries = [i for i, (tail, _) in results.items() if extra.insert(i, tail)]
        receipts.append((len(basis.rows), results, queries))
    return basis, measured, receipts


def bound(basis, measured, columns, direct=None):
    # Signed opening x_i is the outward change at the smaller address.
    orientation = {i: 1 - load(i[0]) for i in columns}
    known = dict(direct or {})
    while True:
        old = len(known)
        for weights, certificate in basis.rows.values():
            rhs = dot(certificate, measured) - dot(weights, known)
            todo = {i: w * orientation[i] for i, w in weights.items() if i not in known}
            lower = -3 * sum(w for w in todo.values() if w > 0)
            upper = -3 * sum(w for w in todo.values() if w < 0)
            check(lower <= rhs <= upper, "outside range")
            if rhs == lower or rhs == upper:
                for i, a in todo.items():
                    known[i] = -3 * orientation[i] if (a > 0) == (rhs == lower) else 0
            elif len(todo) == 1:
                i, a = next(iter(todo.items()))
                known[i] = F(rhs) / (a * orientation[i])
        if len(known) == old:
            return known


def peers(panels, raw):
    """Follow-up. First increment with just one quiet owner, in listed orientation."""
    extra = {}
    for j, i in ((155, 6), (261, 0), (278, 0), (657, 4), (691, 5), (769, 1)):
        p = panels[j]
        check(sum(p["taps"][i][6:8]) == 1, "one quiet owner")
        extra[j, 1, i] = operators(p)[2][0][i], F(raw[j]["peer"][str(i)])
    return extra


def unseal(columns):
    truth = {}
    for p in json.loads(gzip.decompress(PATCH.read_bytes())):
        for tap, x in zip(p["taps"], p["e"], strict=True):
            if tap[8]:
                key, s = contact(tap)
                check(truth.setdefault(key, x * s) == x * s, "inconsistent openings")
            else:
                check(x == 0, "quiet opening")
    check(sorted(truth) == columns, "columns")
    return truth


def verify_recipes(results, evidence, truth):
    """Check the actual identities of linear forms separately from their values."""
    for key, (tail, recipe) in results.items():
        row, value = tail.copy(), dot(tail, truth)
        for label, gain in recipe.items():
            weights, reading = evidence[label]
            add(row, weights, gain)
            value += reading * gain
        check(row == {key: 1} and value == truth[key], "incorrect recipe")


def invisible(results, faces, truth, signs):
    """Check all-time invisible directions by their face sums, including exterior faces."""
    cycles = defaultdict(dict)
    for i, (tail, _) in results.items():
        check(len(tail) <= 1, "non-disjoint target dependence")
        for k, a in tail.items():
            cycles[k][i] = a
    incident = {i: set() for cycle in cycles.values() for i in cycle}
    for f, row in faces.items():
        for i in row.keys() & incident.keys():
            incident[i].add(f)
    check(all(len(fs) == 2 for fs in incident.values()), "missing external face")
    records, changed = [], {}
    for k, cycle in sorted(cycles.items()):
        check(cycle[k] == 1 and len(cycle) in (2, 3), "unsupported dimension")
        support = set.union(*(incident[i] for i in cycle))
        check(all(dot(faces[f], cycle) == 0 for f in support), "nonzero circulation")
        # Which parameter values put a contact exactly at a half?
        midpoint = {i: (F(-3, 2) * signs[i] - truth[i]) / a for i, a in cycle.items()}
        if len(set(midpoint.values())) == 1:
            add(changed, cycle, midpoint[k])
        records.append(
            {
                "faces": sorted(support),
                "directions": [
                    [*i, str(a), str(midpoint[i])] for i, a in sorted(cycle.items())
                ],
                "joint_halves": len(set(midpoint.values())) == 1,
            }
        )
    check(all(dot(row, changed) == 0 for row in faces.values()), "visible change")
    check(
        all((truth[i] + x) * signs[i] == F(-3, 2) for i, x in changed.items()),
        "midpoints",
    )
    return records, changed


def interval_control(truth, evidence, extra, signs):
    """A sharp, non-half alternative invisible on both waits, visible to a peer."""
    x = (1458034274, 1458034369)
    z = (1458022881, 1458022883)
    change = {
        (1458022800, 1458034272): -3,
        z: 3,
        x: F(6, 5),
        (1458034286, 1458034287): F(9, 5),
    }
    check(all(-3 <= signs[i] * (truth[i] + a) <= 0 for i, a in change.items()), "range")
    check(
        all(dot(row, change) == 0 for row, _ in evidence.values()),
        "detected by quiet pair",
    )
    peer = (278, 1, 0)
    check(dot(extra[peer][0], change) == F(2, 15), "peer response")
    return [[*i, str(truth[i]), str(truth[i] + a)] for i, a in sorted(change.items())]


def run():
    panels, signals, follow = acquire()
    targets, columns, faces, banks = bank(panels, signals)
    extra = peers(panels, follow)
    signs = {i: 1 - load(i[0]) for i in columns}
    check(all(sorted(map(load, i)) == [0, 2] for i in columns), "initial loads")
    # Freeze the unrestricted and bounded inferences before reading any source.
    basis, measured, phases = reconstruct(targets, banks)
    known = bound(basis, measured, columns)
    x, z = (1458034274, 1458034369), (1458022881, 1458022883)
    combination = {x: -5, z: 2}
    tail, proof = basis.reduce(combination)
    check(
        not tail and dot(proof, measured) == 0 and signs[x] == signs[z] == -1,
        "continuous bound",
    )
    # Six additional first increments reach the all-time limit without a second wait.
    _, _, short = reconstruct(targets, [banks[0] | extra])
    short_rank, short_results, short_added = short[0]
    quiet_only = Span()
    quiet_only.rows = basis.rows.copy()
    for k, (row, y) in extra.items():
        if k[0] not in (155, 278, 769):
            continue
        check(basis.insert(k, row), "dependent extra meter")
        measured[k] = y
    peer_results = {i: basis.reduce({i: 1}) for i in targets}
    query = Span()
    added = [i for i, (t, w) in peer_results.items() if query.insert(i, t)]
    phases.append((len(basis.rows), peer_results, added))
    full = banks[0] | banks[1]
    both = full | extra
    truth = unseal(columns)
    check(all(dot(row, truth) == y for row, y in both.values()), "meter prediction")
    check(all(truth[i] == v for i, v in known.items()), "interval calculation")
    check(all(-3 <= signs[i] * truth[i] <= 0 for i in columns), "archive interval")
    check(truth[x] == 0, "control starting point")
    cycles, halves = invisible(peer_results, faces, truth, signs)
    verify_recipes(short_results, banks[0] | extra, truth)
    check(len(short_added) == len(cycles) == len(added), "one-wait dimension")
    check(
        {i for i, (t, _) in short_results.items() if t}
        == {i for i, (t, _) in peer_results.items() if t},
        "one-wait comparison",
    )
    missing = set(targets) - set(known)
    check(missing == set(halves) | {x}, "interval completion")
    endpoint = interval_control(truth, full, extra, signs)

    interval_queries = [x] + [
        tuple(c["directions"][0][:2]) for c in cycles if c["joint_halves"]
    ]
    check(
        not (set(halves) & {tuple(row[:2]) for row in endpoint}), "overlapping controls"
    )
    resolved = bound(
        quiet_only, measured, columns, {i: truth[i] for i in interval_queries}
    )
    check(all(resolved.get(i) == truth[i] for i in targets), "ten-report completion")
    stats = []
    for rank, results, queries in phases:
        verify_recipes(results, both, truth)
        forced = {i: w for i, (t, w) in results.items() if not t}
        stats.append(
            {
                "rank": rank,
                "identified": len(forced),
                "needed": len(queries),
                "address_queries": queries,
                "vacancy_readings": dict(
                    Counter(str(signs[i] * truth[i]) for i in forced)
                ),
                "max_error_gain": str(
                    max(sum(map(abs, w.values())) for w in forced.values())
                ),
            }
        )

    def describe(recipe):
        return [
            [*key, str(measured[key]), str(gain)]
            for key, gain in sorted(recipe.items())
        ]

    # On this archive every unresolved parameter in the peer bank is itself a target.
    check({t for i in added for t in peer_results[i][0]} <= set(targets), "query basis")
    for i in added:
        basis.insert(i, {i: 1})
        measured[i] = truth[i]
    complete = {i: basis.reduce({i: 1}) for i in targets}
    check(all(not t for t, w in complete.values()), "unresolved")
    verify_recipes(complete, both | {i: ({i: 1}, truth[i]) for i in added}, truth)
    for i, (_, recipe) in complete.items():
        check(dot(recipe, measured) == truth[i], "completion")
    codes = []
    for i in targets:
        for stage, (_, results, _) in enumerate(phases, 1):
            tail, w = results[i]
            if not tail:
                break
        else:
            stage, w = 4, complete[i][1]
        from_link = [
            [*key, str(measured[key]), str(a)] for key, a in w.items() if len(key) == 2
        ]
        remote = describe({k: v for k, v in w.items() if len(k) == 3})
        codes.append([*i, signs[i], truth[i], stage, remote, from_link])
    check(
        any(a[3] and a[4] == 1 and len(a[5]) == 1 for a in codes),
        "no sensitivity control",
    )
    first = next(a for a in codes if a[3] and a[4] == 1 and len(a[5]) == 1)
    reversed_prediction = -F(first[5][0][3]) * F(first[5][0][4])
    check(reversed_prediction == -first[3] != first[3], "sign control")
    check(
        len(proof) == 6 and sum(map(abs, proof.values())) == 1206,
        "six meter check",
    )
    return {
        "release": RELEASE,
        "run": RUN,
        "manifest_sha256": MANIFEST,
        "strict_unknowns": len(columns),
        "central_contacts": len(targets),
        "nonzero_rows_by_wait": [len(b) for b in banks],
        "first_with_six_peers": {
            "rank": short_rank,
            "needed": len(short_added),
            "identified": sum(not t for t, w in short_results.values()),
        },
        "stages": stats,
        "cycles": cycles,
        "interval_identified": len(targets) - len(missing),
        "interval_queries": interval_queries,
        "control": endpoint,
        "relation": describe(proof),
        "peers": [
            [*k, panels[k[0]]["ids"][:2], panels[k[0]]["taps"][k[2]], str(y)]
            for k, (_, y) in extra.items()
        ],
        "reversed_meter_prediction": int(reversed_prediction),
        "sign_control": first,
        "final_vacancy_readings": dict(
            Counter(str(signs[i] * truth[i]) for i in targets)
        ),
        "recipes": codes,
    }


def encode(data):
    # Keep each exact recovery formula on a separate line for inspection.
    meta = {k: v for k, v in data.items() if k != "recipes"}
    records = ",\n".join("    " + json.dumps(r) for r in data["recipes"])
    return (
        json.dumps(meta, indent=2)[:-2] + ',\n  "recipes": [\n' + records + "\n  ]\n}\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    raw = encode(data)
    receipt = HERE / "record.json"
    if args.write:
        receipt.write_text(raw)
    check(receipt.read_text() == raw, "changed receipt")
    print([(s["identified"], s["needed"]) for s in data["stages"]])
    print(data["interval_identified"], data["final_vacancy_readings"])
