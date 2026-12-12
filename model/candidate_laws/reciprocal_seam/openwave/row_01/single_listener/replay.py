"""Timed comparison of unknown writes against the two responses of an intact parent."""

import argparse
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from ...row_02.catalogue_balance import listeners as lead

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[6] / "large-defect-collider/docs/LSS"
check = lead.require
ROUTE = lead.HERE / "listeners.json"


def neighborhood(get):
    """Complete the two listening faces and their neighbours on the checked block."""
    listeners, original = lead.geometry(get)
    tap = lead.TAPS[1]
    start = lead.WRITES[:2] + [tap]

    @cache
    def peer(d):
        i, slot = d
        _, adj, _, rev, row, _ = get(i)
        j, back = adj[slot], rev[slot]
        _, adj2, _, rev2, row2, _ = get(j)
        status = row[4 + slot] >> 4
        check(
            (adj2[back], rev2[back]) == d and status == row2[4 + back] >> 4,
            "reciprocity",
        )
        check(
            status in (0, 1, 3)
            and (status != 3) == bool((row[7] >> slot) & (row2[7] >> back) & 1),
            "enrollment",
        )
        return (j, back), status != 3

    side, sizes = {}, []

    def visit(edge):
        if edge in side:
            return
        todo, seen = [edge], set()
        while todo:
            d = todo.pop()
            if d in seen:
                continue
            x, n = d, 0
            while True:
                check(x not in seen and x not in side, "face orbit")
                seen.add(x)
                (j, s), enrolled = peer(x)
                if not enrolled:
                    todo.append((j, s))
                n += 1
                x = (j, (s + 1) % 3)
                if x == d:
                    break
            check(n in (5, 6), "elementary corners")
        side.update(dict.fromkeys(seen, len(sizes)))
        sizes.append(len(seen))

    visit(tap)
    visit(peer(tap)[0])
    check(sizes == [6, 12], "listener rim")
    for d in sorted(side):
        other, live = peer(d)
        if live:
            visit(other)
    edges = list(start)
    marked = set(edges) | {peer(d)[0] for d in edges}
    check(len(marked) == 6 and marked <= side.keys(), "missing source")
    for d in sorted(side):
        other, live = peer(d)
        if live and d not in marked:
            edges.append(d)
            marked.update((d, other))
    left = [side[d] for d in edges]
    right = [side.get(peer(d)[0], -1) for d in edges]
    check(all(first >= 2 or r >= 0 for first, r in zip(left, right)), "guard")
    chart = dict(left=left, right=right, faces=len(sizes), corners=sizes)
    return {"chart": chart, "sites": original["sites"][:3], "listener": listeners[1]}


def trace(chart, xyz):
    """Independent exact face drift, using the gauge orientation of each active seam."""
    edges = list(zip(chart["left"], chart["right"], strict=True))
    E = [F(0)] * len(edges)
    B = [F(0)] * chart["faces"]
    out = []
    for channel, x in zip([0, 1, 1], xyz, strict=True):
        E[channel] += x
        for f, k in enumerate(chart["corners"]):
            turn = sum(
                (int(first == f) - int(r == f)) * v for v, (first, r) in zip(E, edges)
            )
            B[f] -= 2 * turn / k
        for i, (first, r) in enumerate(edges):
            E[i] += (B[first] - (B[r] if r >= 0 else 0)) / 3
        out.append(E[2])
    return out


def recover(readings, calib):
    """Units of the intact parent. Only the three timed results and two parent runs enter."""
    h, j = calib
    a, b, c = readings
    check(h[0] and j[1] and not j[0], "blind or acausal parent")
    x = a / h[0]
    y = (b - h[1] * x) / j[1]
    z = (c - h[2] * x - j[2] * y) / j[1]
    return (x, y, z)


def timed(row):
    return tuple(map(F, row["timed"]))


def check_arms(payload, result):
    arms = result["arms"]
    h, j = timed(arms["parentAH"]), timed(arms["parentOut"])
    references = (h, j)
    for k, r in enumerate(result["basis"]):
        truth = [int(i == k) for i in range(3)]
        check(trace(payload["chart"], truth) == list(timed(r)), "calibration")
    for arm in (
        list(arms["orders"])
        + [arms["blank"], arms["parentAH"], arms["parentOut"], arms["parentAB"]]
        + sum(
            (v if isinstance(v, list) else [v] for v in result["controls"].values()), []
        )
    ):
        inferred = recover(timed(arm), references)
        # Only here open the local comparison.
        x, y, z = map(F, arm["writes"])
        check(
            list(timed(arm)) == trace(payload["chart"], [x, y, z]), "field prediction"
        )
        check(tuple(3 * n for n in inferred) == (x, y, z), "signed inference")
        check(F(arm["beforeWait"]) == (y - x) / 9, "joint inference")
        arm.update(
            parentUnits=list(map(str, inferred)),
            parentTotal=inferred[0] + inferred[1] == 1,
            returned=inferred[1] + inferred[2] == 0,
            endpoint=inferred[:2] in ((0, 1), (1, 0)),
            sameMagnitude=abs(F(arm["beforeWait"])) == abs(j[1]),
        )
    check(
        len(arms["orders"]) == 4
        and all(r["probability"] == 0.25 for r in arms["orders"]),
        "terms",
    )
    check(
        sorted(r["parentUnits"] for r in arms["orders"])
        == [["0", "1", "-1"]] * 2 + [["1", "0", "0"]] * 2,
        "order coverage",
    )
    check(timed(arms["parentAB"]) != j, "blind to return")
    for r in arms["orders"]:
        check(r["endpoint"] and r["returned"] and r["sameMagnitude"], "non-endpoint")
        check(r["snapshots"][0] == r["snapshots"][2], "return failed")
    check(
        all(
            not r["sameMagnitude"]
            for k in ("quarter", "half", "overshoot")
            for r in result["controls"][k]
        ),
        "fixed-total control",
    )
    false_friend = result["controls"]["changedTotal"]
    check(
        false_friend["sameMagnitude"] and not false_friend["parentTotal"],
        "total control",
    )
    check(not result["controls"]["noReturn"]["returned"], "absent return")
    return result


def run(payload):
    original = json.loads(ROUTE.read_bytes())
    same = BASE / "data/observer-readings/charged-route.json"
    if same.exists():
        check(same.read_bytes() == ROUTE.read_bytes(), "public catalogue")
    check(
        original["manifest"] == lead.MANIFEST
        and payload["listener"] == original["listeners"][1],
        "run or pair",
    )
    trial = subprocess.run(
        ["node", HERE / "timed.mjs", BASE],
        input=json.dumps(dict(**payload, engine=original["engine"])),
        capture_output=True,
        text=True,
    )
    check(trial.returncode == 0, trial.stderr)
    result = check_arms(payload, json.loads(trial.stdout))
    older = original["arms"]
    check(
        {r["beforeWait"] for r in result["arms"]["orders"]}
        == {older[a]["increments"][1] for a in ("one", "upper")},
        "earlier product comparison",
    )
    check(
        result["arms"]["parentAB"]["beforeWait"] == older["double"]["increments"][1],
        "earlier parent comparison",
    )
    return dict(
        release=lead.RELEASE,
        run=lead.RUN,
        manifest=lead.MANIFEST,
        lead=original["lead"],
        units="e/3",
        timing="one matched 1/3 field step per operation, from the same opening",
        write_order=["A to H", "A to B", "A to B"],
        site_order=["A", "H", "B"],
        route_sha256=sha256(ROUTE.read_bytes()).hexdigest(),
        engine=original["engine"],
        **payload,
        **result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=lead.ARCHIVE)
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--mounted", action="store_true", help="Rebuild the guard from the release."
    )
    args = parser.parse_args()
    path = HERE / "record.json"
    if args.mounted or args.write:
        payload = neighborhood(lead.native(args.archive, BASE))
    else:
        stored = json.loads(path.read_bytes())
        payload = {k: stored[k] for k in ("sites", "chart", "listener")}
    result = run(payload)
    body = json.dumps(result, indent=2) + "\n"
    if args.write:
        path.write_text(body)
    check(path.read_text() == body, "changed receipt")
    print("Verified", result["lead"], result["listener"])
