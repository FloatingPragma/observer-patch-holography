"""Compare a v5 source report to an independently acquired sibling reading."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from math import isclose, log
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.base.electric import flux_after
from model.candidate_laws.reciprocal_seam_v5 import marginals, sharp
from model.candidate_laws.reciprocal_seam_v5.dynamics import LOADS, Q, price, write

from . import records

NATIVE = (F(1, 7), F(5, 7), F(1, 7))
HERE = Path(__file__).resolve().parent


def check(ok, why):
    if not ok:
        raise ValueError(why)


def route(owners, addresses):
    """Check the entire local condition, then predict B before reading its copy."""
    x, b, y, z, d = addresses
    base = 4 * (x // 4)
    family = range(base, base + 4)

    def graph(i):
        return owners[i]["neighbors.u32"]

    def slot(i, j):
        return graph(i).index(j)

    def row(i):
        return owners[i]["rows.u8"]

    def tape(i):
        return owners[i]["visits.u8"]

    def electric(i):
        return owners[i]["electric.i8"]

    def start(i):
        return tape(i)[0]

    def rank(i, j):
        s = slot(i, j)
        data = row(i)
        val = data[8 + 2 * s] + 256 * data[9 + 2 * s]
        check((val == 0) == (data[4 + s] >> 4 == 3), "enrollment")
        return val

    def active(i):
        return sorted((rank(i, j), j) for j in graph(i) if rank(i, j))

    def service(i, j, first, second):
        u = sharp.draw(first, second, 0, i, j, seed, 0)
        check(rank(i, j) == rank(j, i) > 0, "event matching")
        for k, peer, before, after, sign in (
            (i, j, first, u.left, 1),
            (j, i, second, u.right, -1),
        ):
            s = slot(k, peer)
            check(
                tape(k)[2 + s] == before
                and tape(k)[5 + s] == after
                and electric(k)[s] == sign * u.flux,
                "sharp endpoint report",
            )
        return u

    seed = records.manifest()["seed"]
    for i in addresses:
        check(start(i) == sharp.stock(row(i)[0], seed, 0, i), "home label")
    check({start(y), start(d)} == {0, 6}, "strict opener")
    check(
        [j for _, j in active(y)] == [d, z, x]
        and active(d)[0][1] == active(z)[0][1] == y,
        "relay order",
    )
    check(active(x)[-1][1] == y and rank(x, b) > 0, "last service")
    # Close over all earlier contacts of X and all contacts of B.
    pending = [(x, rank(x, y)), (b, 65536)]
    held = set()
    while pending:
        i, t = pending.pop()
        check(LOADS[start(i)] == 1 and i not in (y, z, d), "unprotected input")
        held.add(i)
        for r, j in active(i):
            if r < t:
                check(LOADS[start(j)] == 1, "prior nonsingle")
                service(i, j, start(i), start(j))
                pending.append((j, r))
    # Only sibling slots enter the registration function. Translate the four
    # owner ids together to retain the exact family, charts and priorities.
    fields = {
        "rows.u8": "primary_rows",
        "neighbors.u32": "neighbors",
        "ports.u8": "mouths",
        "reverse.u8": "reverse",
    }
    board = {
        v: np.array([owners[k][field] for k in family], dtype=int)
        for field, v in fields.items()
    }
    board["primary_rows"] = board["primary_rows"].astype("u1")
    board["neighbors"] -= base
    inside = [
        (i - base, j - base)
        for i in family
        for _, j in active(i)
        if j in family and j > i
    ]
    check(marginals.gates(board, inside)[x - base] == (b - base, 1), "sibling seat")
    opener = service(y, d, start(y), start(d))
    source = service(y, z, opener.left, start(z))
    step = service(y, x, source.left, start(x))
    # No exchange leaves X's original single in place. A transfer replaces
    # it with a nonsingle, and the last contact cannot restore the reference.
    predicted = LOADS[step.right] == 1
    check(row(x)[22] == (1 if predicted else 2), "source eligibility")
    copied = row(b)[37 + slot(b, x)]
    meter = electric(b)
    check((meter[7] == slot(b, x)) == predicted, "receiver booking")
    delta = None
    if predicted:
        delta = meter[3] - meter[4]
        check(
            delta == Q[start(x)] - Q[start(b)]
            and copied == 8 + 2 * row(x)[31] + row(x)[32],
            "receiver signal",
        )
    else:
        check(
            copied == 255 and meter[7] == meter[3] == meter[4] == -128,
            "unearned receiver report",
        )
    return {
        "X_B_Y_Z_D": addresses,
        "labels": [start(i) for i in addresses],
        "protected": sorted(held),
        "dependency_ranks_YD_YZ_XB_YX": [
            rank(i, j) for i, j in ((y, d), (y, z), (x, b), (y, x))
        ],
        "j_YZ": source.flux,
        "j_YX": step.flux,
        "grant": predicted,
        "receiver_delta": delta,
        "receiver_copy": copied,
    }


def terms(a, b):
    """Equiprobable sharp terms. Verify counts, label placements and amplitudes."""
    events = write(a, b)
    n = {0: 1, 1: 2, 2: 4}[abs(LOADS[a] - LOADS[b])]
    check(
        len(events) == n
        and all(
            isclose(abs(v.amplitude) ** 2, 1 / n, rel_tol=0, abs_tol=3e-16)
            for v in events
        ),
        "Born column",
    )
    if n == 4:
        check(sorted(t.left for t in events) == [4, 4, 5, 5], "strict weights")
    elif n == 2:
        check(
            {(v.left, v.right) for v in events} == {(a, b), (b, a)}, "both placements"
        )
    return [(t, F(1, n)) for t in events]


def column(y, d, z, x, b, reverse=False):
    """Sum actual sharp histories, leaving the private collar unobserved."""
    out = defaultdict(F)
    read = defaultdict(F)
    for h, p in terms(y, d):
        for l, q in terms(h.left, z):
            # Moving Y-X before Y-Z is an explicit order control. Y-X is
            # then quiet, so the same Y-Z terms and costs still apply.
            for k, r in terms(h.left if reverse else l.left, x):
                w = p * q * r
                grant = LOADS[k.right] == 1
                out["p"] += w
                out["j"] += w * l.flux
                out["source"] += w * price(l)
                out["next"] += w * price(k)
                out["opener"] += w * price(h)
                out["charged_and_lost"] += w * int(l.flux != 0 and not grant)
                out["grant"] += w * int(grant)
                if grant:
                    check(k.right == x, "custody")
                    sent = flux_after(b, x, x, b)
                    back = flux_after(x, b, b, x, sent)
                    check(back == 0, "return")
                    read[sent - back] += w
                else:
                    read[None] += w
    # Different exact computation. Eliminate all unobserved homes on the
    # load-and-custody register to obtain X's stationary-original mass.
    initial = {0: LOADS[y], 1: LOADS[d], 2: LOADS[z], 3: 1}
    edges = [(0, 1), (0, 3), (0, 2)] if reverse else [(0, 1), (0, 2), (0, 3)]
    cone = {0, 1} if reverse else {0, 1, 2}
    final = marginals.distribution(initial, edges, cone, [3])
    check(
        out["p"] == 1 and out["grant"] == final.get((marginals.HOME,), F()),
        "independent retention",
    )
    check(
        read[None] == 1 - out["grant"] and read[Q[x] - Q[b]] == out["grant"],
        "erasure channel",
    )
    return dict(out)


def verify_columns(motifs):
    tally = 0
    for motif in motifs:
        _, b, y, _, d = motif["labels"]
        check(Q[4] - Q[b] != Q[5] - Q[b], "weak messages not resolved")
        for z in range(7):
            mark = int(LOADS[z] != 1)
            for x in range(1, 6):
                u = column(y, d, z, x, b)
                v = column(y, d, z, x, b, True)
                check(
                    u["source"] == v["source"] == F(mark, 8) and v["grant"] == 1,
                    "order control",
                )
                check(
                    u["grant"] == 1 - F(mark, 4)
                    and u["charged_and_lost"] == F(mark, 8),
                    "joint reading",
                )
                check(u["next"] == F(mark * (Q[x] - Q[z]) ** 2, 72), "transfer price")
                check(
                    u["opener"] == F(1, 4) and u["j"] == F(3 * (1 - LOADS[z]), 4),
                    "origin and sign",
                )
                tally += 1
    return tally


def mixtures():
    # Four signed, finite endpoints span both directions of the source
    # simplex. Symmetric heating and an equal-price contrast are held out.
    directions = {
        "vacancy": (1, -1, 0),
        "double": (0, -1, 1),
        "symmetric": (1, -2, 1),
        "imbalance": (1, 0, -1),
    }
    targets = {"reference": NATIVE}
    for name, d in directions.items():
        for sign in (-1, 1):
            targets[name + ("+" if sign == 1 else "-")] = tuple(
                a + sign * F(b, 14) for a, b in zip(NATIVE, d, strict=True)
            )
    output = {}
    for name, p in targets.items():

        def average(msg, weights=p):
            zed = [column(0, 6, z, msg, 4) for z in (0, 1, 6)]
            return {
                k: sum(a * v[k] for a, v in zip(weights, zed, strict=True))
                for k in zed[0]
            }

        weak1, weak2, colour = map(average, (4, 5, 1))
        col = {k: (weak1[k] + weak2[k]) / 2 for k in weak1}
        w = col["source"]
        availability = col["grant"]
        check(availability == 1 - 2 * w and col["next"] == w / 2, "withheld response")
        s = -sum(float(i) * log(float(i)) for i in p)
        kl = sum(float(i) * log(float(i / j)) for i, j in zip(p, NATIVE, strict=True))
        check(
            abs(s + 4 * log(5) * float(availability) - log(7) - 3 * log(5) + kl)
            < 4e-15,
            "entropy residual",
        )
        output[name] = {
            "p": p,
            "mean_YZ": col["j"],
            "W": w,
            "A": availability,
            "charged_and_lost": col["charged_and_lost"],
            "weak_next": col["next"],
            "colour_next": colour["next"],
            "nats": round(s, 13),
            "KL": round(kl, 13),
        }
    return output


def fixed_inventory(motifs, data):
    """Prepare by permuting whole labels among X, Z and idle reserve homes."""
    tested = 0
    for m in motifs:
        x, _, _, z, _ = m["X_B_Y_Z_D"]
        base = {i: data[i]["visits.u8"][0] for i in (x, z, *records.RESERVES)}
        for weak in (4, 5):
            for offered in (0, 1, 6):
                changed = base.copy()
                for who, goal in ((x, weak), (z, offered)):
                    spare = records.RESERVES[goal]
                    changed[who], changed[spare] = changed[spare], changed[who]
                check(
                    changed[x] == weak
                    and changed[z] == offered
                    and sorted(changed.values()) == sorted(base.values()),
                    "stock inventory",
                )
                tested += 1
    return tested


def result():
    data = records.read()
    for label, i in enumerate(records.RESERVES):
        check(
            data[i]["visits.u8"][0] == label
            and all(r >> 4 == 3 for r in data[i]["rows.u8"][4:7]),
            "idle reserve",
        )
    motifs = [route(data, r) for r in records.ROUTES]
    check(
        len({i for m in motifs for i in m["protected"] + list(m["X_B_Y_Z_D"][2:])})
        == sum(len(m["protected"]) + 3 for m in motifs),
        "overlapping source banks",
    )
    return {
        "manifest_sha256": records.PIN,
        "job": records.manifest()["job"],
        "idle_labels_0_to_6": records.RESERVES,
        "recorded": motifs,
        "inventory_checks": fixed_inventory(motifs, data),
        "column_checks_per_order": verify_columns(motifs),
        "prepared": mixtures(),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--mounted",
        type=Path,
        help="Path to the observations folder, verifies all six contributing arrays",
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if args.mounted:
        check(
            records.extract(args.mounted)
            == json.loads((HERE / "level10.json").read_bytes()),
            "excerpt mismatch",
        )
    report = json.dumps(result(), default=str, indent=2, allow_nan=False) + "\n"
    output = HERE / "balance.json"
    if args.write:
        output.write_text(report)
    else:
        check(report == output.read_text(), "stale receipt")
    print(
        "Five recorded routes. Exact source, booking, price and order controls passed."
    )


if __name__ == "__main__":
    main()
