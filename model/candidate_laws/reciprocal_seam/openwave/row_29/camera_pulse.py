"""First magnetic receipts of a released charge loop on the Level 202 camera."""

import argparse
from collections import defaultdict, deque
from fractions import Fraction
import json
from pathlib import Path

from ...electric import CHARGE_THIRDS, DOUBLE, VACANT, repair_terms
from ..receipts import matches
from ..row_04.local_visibility import aperture
from ..row_04.phase_domain import APERTURE_SHA256, HERE as CAMERA_DIR, require
from .finite_pulse import STEP, charge_reference, edge, prepare, sides


OUT = Path(__file__).with_name("camera-pulse.json")
SOURCE = (1557806150, 1557806151)
HORIZON = 32
THRESHOLDS = (Fraction(1, 100), Fraction(1, 10**6), Fraction(1, 10**12))


def signed_incidence(faces):
    """Signed canonical face boundaries indexed by their undirected seams."""
    incidence = defaultdict(list)
    for i, face in enumerate(faces):
        for a, b in sides(face):
            incidence[edge(a, b)].append((i, 1 if a < b else -1))
    return dict(incidence)


def load_chart():
    chart = aperture()  # Authenticates the source, contact words and camera wiring by digest.
    camera = json.loads((CAMERA_DIR / "phase-aperture.json").read_bytes())
    require(chart.gateways[SOURCE] == (49, 24, 18, -3), "Unexpected rank-49 electric contact")
    (launch, _), = signed_incidence(chart.faces)[SOURCE]
    return camera, tuple(sorted(chart.edges)), chart.faces, launch


def prepare_arms(edges, faces, birth, launch):
    """Repeat the registered sharp birth with the charged stock parked or sent around the face."""
    a, b, _, first, second, outward = birth
    require((first >> 4, second >> 4) == (1, 1) and {first & 3, second & 3} == {0, 2}
            and abs(outward) == 3, "The registered branch must transfer a full negative charge")
    donor, home = (a, b) if first & 3 == 2 else (b, a)
    cycle = faces[launch]
    pivot = cycle.index(home)
    loop = cycle[pivot:] + cycle[:pivot]
    require(edge(a, b) in {edge(p, q) for p, q in sides(loop)}, "Source gateway is off the launch face")
    ports = defaultdict(list)
    for p, q in edges:
        ports[p].append((None, q))
        ports[q].append((None, p))
    references, initial = charge_reference(ports, donor, loop)
    require(len(references) == 3 and set(references).isdisjoint(loop), "Bad charge reference")
    # Read the archived change in its recorded direction on both compatible collar terms.
    in_words = (DOUBLE, VACANT) if a == donor else (VACANT, DOUBLE)
    incoming = initial.get(edge(a, b), 0)
    terms = [t for t in repair_terms(*in_words, incoming) if t.flux - incoming == outward]
    require(len({t.collar for t in terms}) == 2 and len({(t.left, t.right, t.flux) for t in terms}) == 1
            and sum(t.amplitude**2 for t in terms) == Fraction(1, 2),
            "The measured source branch must retain both collar outcomes")
    arms = [prepare(edges, faces, initial, references, donor, home, route)
            for route in ((), loop, (home, *reversed(loop[1:])))]
    parked, positive, negative = (field for field, _ in arms)
    target_stocks = arms[0][1]
    target_charge = {p: CHARGE_THIRDS[word] for p, word in target_stocks.items()}
    require((target_stocks[a], target_stocks[b]) == (terms[0].left, terms[0].right)
            and all(stocks == target_stocks and field.divergence() == target_charge for field, stocks in arms),
            "Unequal material preparations or unbalanced field after the closed booking")
    current = {edge(p, q): 3 if p < q else -3 for p, q in sides(loop)}
    for p, q in edges:
        value = current.get((p, q), 0)
        require(positive.read(p, q) - parked.read(p, q) == value == parked.read(p, q) - negative.read(p, q),
                "The native swaps must produce the two opposite signed currents")
    return (parked, positive, negative), {"gateway": list(birth), "charged_station": home,
                                         "compensators": references, "positive_route": list(loop)}


def first_front(faces, launch):
    """Predict the first magnetic read from signed shortest face paths on an orientable component."""
    dual = [dict() for _ in faces]
    for incident in signed_incidence(faces).values():
        require(len(incident) <= 2, "More than two faces meet a seam")
        if len(incident) == 2:
            (i, a), (j, b) = incident
            require(j not in dual[i], "Two faces share several seams")
            dual[i][j] = dual[j][i] = -a * b
    distance, orientation, paths = {launch: 0}, {launch: 1}, {launch: 1}
    queue = deque([launch])
    while queue:
        i = queue.popleft()
        for j, sign in dual[i].items():
            if j not in distance:
                distance[j] = distance[i] + 1
                orientation[j] = orientation[i] * sign
                paths[j] = 0
                queue.append(j)
            require(orientation[i] * sign == orientation[j], "The field chart has a frustrated face cycle")
            if distance[j] == distance[i] + 1:
                paths[j] += paths[i]
    # With E_0 = 3 C e_launch and B_0 = 0, B_1 = -3h C^t C e_launch.
    # At a new distance d, only d off-diagonal factors can reach the receiver.
    front = {i: (d, 3 * STEP**(2*d-1) * orientation[i] * paths[i])
             for i, d in distance.items() if d}
    front[launch] = (1, -3 * STEP * len(faces[launch]))
    return front


def observe(faces, fields, horizon, thresholds):
    """Integrate six signed seam reads per face and compare to the native magnetic words."""
    parked, positive, negative = fields
    accumulated = [Fraction(0)] * len(faces)
    arrivals = [[None, None, *([None] * len(thresholds))] for _ in faces]
    rims = [sides(face) for face in faces]
    for tick in range(1, horizon + 1):
        for i, rim in enumerate(rims):
            accumulated[i] -= STEP * sum(positive.read(a, b) - parked.read(a, b) for a, b in rim)
        for field in fields:
            field.step(STEP)
        for i, face in enumerate(faces):
            contrast = accumulated[i]
            measured = positive._magnetic[face] - parked._magnetic[face]
            require(contrast == measured == parked._magnetic[face] - negative._magnetic[face],
                    "Magnetic reading disagrees with the rim meter or the reverse loop")
            if not contrast:
                continue
            row = arrivals[i]
            if row[0] is None:
                row[:2] = [tick, str(contrast)]
            for j, threshold in enumerate(thresholds, 2):
                if row[j] is None and abs(contrast) >= threshold:
                    row[j] = tick
    return arrivals


def result():
    camera, edges, faces, launch = load_chart()
    birth, = [g for g in camera["gateways"] if tuple(g[:2]) == SOURCE]
    fields, source = prepare_arms(edges, faces, birth, launch)
    front = first_front(faces, launch)
    require(max(t for t, _ in front.values()) <= HORIZON, "Horizon truncates the predicted front")
    # A stopped field step is an exact fixed point; keep the positive loop current at launch.
    field = fields[1]
    before = [field.read(*seam) for seam in edges]
    field.step(Fraction(0))
    require([field.read(*seam) for seam in edges] == before and not any(field._magnetic.values()),
            "Stopped clock changed the launched field")
    rows = observe(faces, fields, HORIZON, THRESHOLDS)
    for i, row in enumerate(rows):
        expected = front.get(i)
        require(row[:2] == ([expected[0], str(expected[1])] if expected else [None, None]),
                "Measured first wave disagrees with signed shortest-path prediction")
    return {"aperture_sha256": APERTURE_SHA256, "manifest_sha256": camera["manifest_sha256"],
            "source": source, "owners": len(camera["sites"]), "enrolled_seams": len(edges),
            "face_order": "lexicographic canonical six-cycles on enrolled seams",
            "launch_face": launch, "step": str(STEP), "last_step": HORIZON,
            "magnetic_unit": "native sharp magnetic word, using e/3 for electric seams",
            "absolute_contrast_thresholds": list(map(str, THRESHOLDS)),
            "columns": ["face", "first_nonzero_step", "signed_first_contrast",
                        *["first_step_at_" + str(e) for e in THRESHOLDS]],
            "receivers": [[i, *row] for i, row in enumerate(rows)]}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = result()
    if args.verify:
        require(matches(OUT, data), "Different camera pulse receipts")
        print("Verified the sharp loop, reciprocal signs and every first face reading.")
    else:
        print(json.dumps(data, indent=2))
