"""A departure and return in home 17's own contact record on an ordinary sphere."""

from collections import Counter
from itertools import pairwise
import json

from flint import arb, ctx
import numpy as np

from ....unison_reply import front, packet
from ...elapsed import circle_runs, flow, ordinary_runs
from ...radar import support
from ...strings import random_runs, validation_runs
from ...watch import patch
from ...watch.ratio import bounds

PANELS = (random_runs, validation_runs, ordinary_runs, circle_runs)
CLOSE = (202612280, 8, 2)
SLOT = (202612297, 38, 2)


def walk(row, lab, start, load):
    """Follow local slots only. The prior and next closes each have one such load."""
    place, k = start, 0
    transfers = []
    while k < 3:
        code = int(row[place, k])
        if code // 27 != load:
            raise ValueError("lost load")
        if code // 3 % 3 != load:
            peer = int(lab[place, k])
            slot = lab[peer].tolist().index(place)
            other = int(row[peer, slot])
            if (code, other) != {2: (68, 52), 0: (12, 28)}[load]:
                raise ValueError(("contact", code, other))
            transfers.append([place, peer, k + 1, slot + 1, code, other])
            place, k = peer, slot
        k += 1
    return place, transfers


def scan(key, arm, counts, returns):
    info, tape, signs = arm
    w = front._words(info)
    closing = w[:, :, -1] // 3 % 3
    evidence = []
    for load in (0, 2):
        previous = None
        for k in range(1, len(w)):
            before, after = [np.flatnonzero(closing[j] == load) for j in (k - 1, k)]
            if len(before) != 1 or len(after) != 1:
                previous = None
                continue
            a, b = int(before[0]), int(after[0])
            lab = tape["lab"][k]
            end, changes = walk(w[k], lab, a, load)
            if end != b:
                raise ValueError("incorrect end")
            counts["unique_intervals"] += 1
            if a != b:
                counts["moves"] += 1
            if previous == b and a != b:
                returns.append([key, k - 1, load, b, a])
            previous = a
            if changes and any(a == x[1] for x in changes):
                counts["return_before_close"] += 1
                contacts = [j for j, row in enumerate(changes) if a in row[:2]]
                last = contacts[-1]
                if contacts[0] != 0 or last < 1:
                    raise ValueError("departure and return")
                evidence.append(
                    dict(
                        key=key,
                        load=load,
                        start_close=k,
                        home=a,
                        local_codes=w[k, a].tolist(),
                        partners=lab[a].tolist(),
                        prior_code=int(w[k - 1, a, -1]),
                        last_index=last,
                        ordered_transfers=changes,
                        hand=flow.track(info, tape["lab"], signs, (a, b, key, load, k)),
                    )
                )
    return evidence


def inventory(faces):
    panels = {}
    short = []
    returns = []
    legs = []
    signatures = set()
    for module in PANELS:
        counts = Counter()
        for key, arm in module.load():
            info, tape, signs = arm
            if info["faces"] != faces:
                raise ValueError("different faces")
            counts["total"] += 1
            counts["writes"] += len(signs)
            counts["zero"] += int(len(signs) == 0)
            counts["one"] += int(len(signs) == 1)
            key = int(key)
            short.extend(scan(key, arm, counts, returns))
            if key == CLOSE[0]:
                for a, b, k in [(5, 13, 8), (13, 5, 9)]:
                    legs.append(flow.track(info, tape["lab"], signs, (a, b, key, 2, k)))
        book = json.loads(module.BOOK.read_bytes())
        for r in book["cases"].values():
            signatures.add(r["seals"][0]["active_sha256"])
        panels[module.BOOK.name] = dict(
            receipt=packet.digest(module.BOOK),
            tapes=packet.digest(module.DATA),
            counts=dict(counts),
        )
    if len(signatures) != 384 or len(legs) != 2 or len(short) != 1:
        raise ValueError("different inventory")
    case = short[0]
    if (case["key"], case["start_close"], case["load"]) != SLOT:
        raise ValueError("different circuit")
    if [*CLOSE, 5, 13] not in returns:
        raise ValueError("missing two-write return")
    if case["hand"]["route"] != [case["home"]] + [
        x[1] for x in case["ordered_transfers"]
    ]:
        raise ValueError("changed route")
    return dict(panels=panels, within=case, round_trips=returns, close=legs)


def chart(gram, faces, seams, record):
    """Use measured angular data with a conservative tolerance on every Gram entry."""
    tol = arb("1e-12")

    def dot(a, b):
        return sum(arb(float(gram[i, j]), tol) for i in a for j in b)

    def separation(a, b):
        cos = dot(a, b) / (dot(a, a) * dot(b, b)).sqrt()
        return cos.acos() * 180 / arb.pi()

    beta = separation(seams[0], seams[10])
    gamma = separation(seams[0], seams[7])
    gap = beta - gamma
    case = record["within"]
    points = [
        sorted(set(faces[x[0]]) & set(faces[x[1]]))
        for x in case["ordered_transfers"][: case["last_index"] + 1]
    ]
    if len(points) != 6 or any(len(p) != 2 for p in points):
        raise ValueError("incorrect crossing count")
    distances = [separation(a, b) for a, b in pairwise(points)]
    if not all((ang - 4) * 3 > gap + 4 for ang in distances):
        raise ValueError("seam angles")
    a, b = record["close"][0]["route"][0], record["close"][0]["route"][-1]
    theta = separation(faces[a], faces[b])
    if not theta - 20 > gap + 4:
        raise ValueError("home angles")
    # Allow the hand to touch any point of each shared side. The first five
    # transfers can use corner 6 and the last one corner 2.
    if any(6 not in p for p in points[:5]) or 2 not in points[-1]:
        raise ValueError("common vertex")
    corner = separation([6], [2])
    if not corner + 5 < 70:
        raise ValueError("corner control")
    # A distinct assignment for the home 5 to home 13 trip and its reverse.
    for leg in record["close"]:
        nodes = leg["route"]
        markers = [9, 9, 8, 8] if nodes[0] == 5 else [8, 8, 9, 9]
        if len(nodes) != 4 or not all(x in faces[u] for x, u in zip(markers, nodes)):
            raise ValueError("contact control")
    alternative = separation([9], [8])
    if not alternative < 70:
        raise ValueError("endpoint control")
    return dict(
        beta=bounds(beta),
        gamma=bounds(gamma),
        difference=bounds(gap),
        points=points,
        angles=[bounds(x) for x in distances],
        centres=bounds(theta),
        corner=bounds(corner),
        other_corner=bounds(alternative),
    )


def ranges(record, faces):
    """Calibrate the very contacts on the ordered path with one reference seam."""
    receipt, chart_faces, _, responses, _ = support.histories()
    if chart_faces.tolist() != faces:
        raise ValueError("bearing panel faces")
    pairs = [set(p) for p in support.runs.PAIRS]
    ids = [pairs.index(set(row[:2])) for row in record["within"]["ordered_transfers"]]
    if ids != [25, 23, 24, 15, 11, 12]:
        raise ValueError("changed seam sequence")
    near, far = ids[2], ids[5]
    checks = []
    for a, b, lag in (
        (7, near, 1),
        (near, 7, 1),
        (7, far, 3),
        (far, 7, 3),
        (near, far, None),
        (far, near, None),
    ):
        source = support.EDGES.index(a)
        signal = responses[source, :, b]
        for tol in (1e-10, 1e-8, 1e-6):
            hits = np.flatnonzero(abs(signal) > tol)
            if (int(hits[0]) if len(hits) else None) != lag:
                raise ValueError("unexpected bearing onset")
        checks.append(
            dict(
                source=a,
                target=b,
                sweeps=[2 * source, 2 * source + 1],
                lag=lag,
                first_four=signal[:4].tolist(),
                max_abs=float(np.max(abs(signal))),
            )
        )
    return dict(receipt=receipt, seam_route=ids, checks=checks)


def report():
    source, faces, seams, gram = patch.read()
    record = inventory(faces)
    distance = ranges(record, faces)
    if distance["receipt"]["receipt"] != source["bearing_receipt"]:
        raise ValueError("different bearing receipt")
    with ctx.workprec(144):
        patch.check(gram, faces, seams)
        return dict(
            chart=source["chart"],
            bearing=source["bearing_receipt"],
            launches=source["launches"],
            distance=distance,
            **record,
            angles=chart(gram, faces, seams, record),
        )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
