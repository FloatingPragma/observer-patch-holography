"""Reconstruct the signed transfer from reciprocal Collider electric readings."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess

import sympy as sp

from ...row_04 import released_phase as source
from ...row_30.collective_response import geometry


HERE = Path(__file__).resolve().parent
COLLIDER = "1fe8ebffd533269d62452c7ec92f0a6fc13eb150"
SENDER, RECEIVER = 1557806886, 1557806150
CONTACT = (1557806904, 1557806884)
CLOCK_CONTACTS = [[SENDER, 1557806887], [RECEIVER, 1557806151]]
WAITS = sorted(set(range(24)) | set(range(0, 91, 5)))
MARK, LISTEN = 70, 218
SCALE = 10**12


def winding(face, owner, direction):
    start = face.index(owner)
    path = [face[(start + i * direction) % len(face)] for i in range(len(face))]
    return list(zip(path, path[1:] + path[:1])) + [
        (path[j], path[j + 1]) for j in range(len(path) - 2, 0, -1)
    ]


def protocol():
    chart = source.load_chart()
    wiring = json.loads(source.WIRING.read_bytes())
    manifest = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    manifest_hash = sha256(manifest.read_bytes()).hexdigest()
    pins = json.loads((HERE.parents[1] / "row_26/agreed_records/receipt.json").read_bytes())
    assert manifest_hash == pins["manifests"]["level202-r7904"] == wiring["manifestSHA256"]
    assert (chart.source == tuple(CLOCK_CONTACTS[1])
            and all(edge in chart.edges for edge in map(tuple, CLOCK_CONTACTS)))
    routes = {
        "forward": winding(chart.faces[2], SENDER, 1),
        "backward": winding(chart.faces[2], SENDER, -1),
        "probe": winding(chart.faces[0], RECEIVER, 1),
    }
    bookings = {
        name: {7 * (i + 1) + offset: edge for offset in ([0, 74, 148] if name == "probe" else [0])
               for i, edge in enumerate(route)}
        for name, route in routes.items()
    }
    early = set(range(1, 16))
    samples = {
        "forward": sorted(early | {MARK + LISTEN + w for w in WAITS} | {MARK + 13 + 70}),
        "backward": [MARK + LISTEN + w for w in (13, 19)],
        "probe": [70, LISTEN],
        "contact": [LISTEN, LISTEN + 13, LISTEN + 19],
    }
    samples["blank"] = sorted(set.union(*(set(v) for v in samples.values())))
    # Each separate local clock starts at rest on a neutral chart. The
    # spectator colour and lower stock balance the two equal-charge colours.
    _, _, sites, divergence, _ = geometry(wiring)
    d = divergence[:-1, :]
    clock_preparations = []
    for a, b in CLOCK_CONTACTS:
        stocks = dict.fromkeys(sites, 0)
        stocks.update({a: 1, b: 2, 1557806904: 1, 1557806171: 5})
        rho = sp.Matrix([source.CHARGE_THIRDS[stocks[p]] for p in sites])
        grad = d.T * (d * d.T).inv() * rho[:-1, :]
        assert divergence * grad == rho
        clock_preparations.append(dict(edge=[a, b], stocks=sorted(stocks.items()),
                                       gradient=[(int(q.p), int(q.q)) for q in grad]))
    req = dict(wasm_sha256=pins["wasm_sha256"], reader_sha256=pins["collider_electric_reader_sha256"],
               edges=chart.edges, faces=chart.faces, stocks=sorted(chart.initial.items()),
               gradient=[(q.numerator, q.denominator) for q in chart.gradient],
               birth=chart.source, clock_preparations=clock_preparations, scatterer=CONTACT,
               bookings=bookings, samples=samples)
    return req, wiring


def observed_frame(records, blank, boundary, left_inverse, h, closed):
    """a from the seam readings, B from the field-only change on those seams."""
    electric = sp.Matrix([sp.Rational(x[0]) - sp.Rational(b[0]) for x, b in zip(records, blank, strict=True)])
    kick = sp.Matrix([sp.Rational(x[1]) - sp.Rational(b[1]) for x, b in zip(records, blank, strict=True)])
    a = left_inverse * electric
    magnetic = left_inverse * kick / h
    if closed:
        assert boundary * a == electric
    assert h * boundary * magnetic == kick
    return a, magnetic


def phase(left, right):
    """Twice the imaginary displacement inner product for c4 action kappa=18."""
    a1, b1 = left
    a2, b2 = right
    return (a1.dot(b2) - b1.dot(a2)) / 18


def gain_from_arrivals(early, edges, boundary, taps, first_gate, first_booking):
    """Identify h² from two local electric records before the next gate.

    On the surveyed strip put A=C C^T and x=h². At its first changed
    appointment a deposit u gives E1=(I-xA)u. Thereafter the displacement
    satisfies E[j+1]=(2I-xA)E[j]-E[j-1], with E[0]=u. The middle tap
    first sees -q*x² in E2 and both west taps first see +q*x³ in E3.
    Any common nonzero strength q cancels. Test these polynomial identities
    from the actual signed rows, without inserting the field reader's gain.
    """
    a, b, _, _, delta = first_gate
    u = sp.zeros(len(edges), 1)
    u[edges.index(tuple(sorted((a, b))))] = (1 if a < b else -1) * delta
    response = boundary * boundary.T
    x = sp.Symbol("h_squared")
    current = u - x * response * u
    previous = u
    profiles = []
    for _ in range(3):
        readings = [sp.expand(current[edges.index(tuple(sorted((p, q))))] * (1 if p < q else -1))
                    for p, q in taps]
        profiles.append(readings)
        previous, current = current, 2 * current - x * response * current - previous
    assert profiles[0] == [0, 0, 0] and profiles[1] == [0, -x**2, 0]
    assert profiles[2][0] == profiles[2][2] == x**3
    assert all(v == ["0", "0", "0"] for v in early[:first_booking])
    middle = [sp.Rational(v) for v in early[first_booking]]
    west = [sp.Rational(v) for v in early[first_booking + 1]]
    assert middle[0] == middle[2] == 0 and middle[1] != 0 and west[0] == west[2]
    return -west[0] / middle[1]


def acquire(collider):
    req, wiring = protocol()
    process = subprocess.run(
        ["node", str(HERE / "native.mjs"), str(collider)], input=json.dumps(req),
        capture_output=True, text=True, check=False,
    )
    if process.returncode:
        raise RuntimeError(process.stderr)
    replay = json.loads(process.stdout)
    edges, _, _, _, boundary = geometry(wiring)
    left_inverse = (boundary.T * boundary).inv() * boundary.T
    branch = replay["birth_branches"][replay["retained_birth"]]
    assert (branch["left"], branch["right"], branch["amplitudeHalves"], branch["collar"]) == (5, 4, -1, -2)
    for kind in ("forward", "backward", "probe"):
        # A completed circuit restores every material word but writes a closed
        # field circulation. Its sign is read from the Collider endpoint pair.
        net = sp.zeros(len(edges), 1)
        for a, b, _, _, delta in replay["stock_log"][kind]:
            net[edges.index(tuple(sorted((a, b))))] += (1 if a < b else -1) * delta
        expected = {"forward": -boundary[:, 2], "backward": boundary[:, 2], "probe": 9 * boundary[:, 0]}
        assert net == expected[kind]
    # The scatterer changes its longitudinal Gauss sector at an open contact.
    # A displacement of this component contributes to the relative dwell work.
    grad = sp.Matrix([sp.Rational(n, d) for n, d in req["gradient"]])
    grad[edges.index(tuple(req["birth"]))] += branch["changeThirds"]
    projector = sp.eye(len(edges)) - boundary * left_inverse
    contact_index = edges.index(tuple(sorted(CONTACT)))
    delta = replay["scatter_moves"][0][4] * (1 if CONTACT[0] < CONTACT[1] else -1)
    assert delta == 1 and replay["scatter_moves"][1][4] == 1
    longitudinal = projector * grad
    delta_norm = 2 * delta * longitudinal[contact_index] + delta**2 * projector[contact_index, contact_index]

    retarded, single, scatter, arrivals = {}, {}, {}, {}
    witness, gains = {}, {}
    for denom, records in replay["tables"].items():
        h = sp.Rational(1, int(denom))
        key = f"h1_{denom}"

        def frame(kind, tick):
            return observed_frame(records[kind][str(tick)], records["blank"][str(tick)],
                                  boundary, left_inverse, h, closed=kind != "contact")

        receiver = frame("probe", LISTEN)
        retarded[key] = {}
        scatter[key] = {}
        for kind, waits in (("forward", WAITS), ("backward", (13, 19))):
            retarded[key][kind] = {}
            for wait in waits:
                marker = frame(kind, MARK + wait + LISTEN)
                retarded[key][kind][str(wait)] = int(round(phase(marker, receiver) * SCALE))
                if wait in (13, 19):
                    vectors = {"mark": marker, "entry": frame("contact", LISTEN + wait),
                               "exit": frame("contact", LISTEN), "receiver": receiver}
                    scatter[key].setdefault(str(wait), {})[kind] = {
                        f"{a}:{b}": int(round(phase(vectors[a], vectors[b]) * SCALE))
                        for a, b in combinations(vectors, 2)
                    }
        single[key] = int(round(phase(frame("forward", MARK + 13 + 70), frame("probe", 70)) * SCALE))
        # The two signed records at the junction read two independent face
        # directions. Both source and reference clocks start at their booking.
        junction = 1557806148
        taps = [(junction, 1557806151), (junction, 1557806192), (RECEIVER, 1557806857)]
        arrivals[key] = []
        for tick in range(1, 16):
            row = []
            for p, q in taps:
                i = edges.index(tuple(sorted((p, q))))
                reading = sp.Rational(records["forward"][str(tick)][i][0])
                blank = sp.Rational(records["blank"][str(tick)][i][0])
                row.append(str((reading - blank) * (1 if p < q else -1)))
            arrivals[key].append(row)
        first, second = sorted(req["bookings"]["forward"])[:2]
        assert first + 2 < second
        read_gain = gain_from_arrivals(arrivals[key], edges, boundary, taps, replay["stock_log"]["forward"][0], first)
        assert read_gain == h**2
        gains[key] = str(read_gain)
        if int(denom) == 3:
            # Raw endpoint readings on matched replicas suffice to recompute
            # the signed h=1/3, thirteen-comparison result without the kernel.
            for kind, tick in (("forward", MARK + 13 + LISTEN), ("probe", LISTEN)):
                raw, blank = records[kind][str(tick)], records["blank"][str(tick)]
                witness[kind] = [[str(sp.Rational(x) - sp.Rational(y)) for x, y in zip(pair, ref, strict=True)]
                                 for pair, ref in zip(raw, blank, strict=True)]
    return dict(release="20261203-electric-seams-v1", member=wiring["run"],
                manifest_sha256=wiring["manifestSHA256"], wiring_sha256=source.WIRING_SHA256,
                collider_commit=COLLIDER, wasm_sha256=req["wasm_sha256"], reader_lf_sha256=req["reader_sha256"],
                birth_endpoints=req["birth"], retained_birth_native_index=replay["retained_birth"],
                birth_instrument=replay["birth_branches"], clock_contacts=replay["verified_clock_contacts"],
                clock_dimer_words=[1, 2], scatterer_contact=CONTACT,
                clock_balancing_stocks=[[1557806904, 1], [1557806171, 5]],
                scatterer_outward_longitudinal_thirds=str(-longitudinal[contact_index]),
                scatterer_exchanged_minus_parked_longitudinal_norm_squared=str(delta_norm),
                scatterer_forward_inverse_gate_records=replay["scatter_moves"],
                stock_gate_records=replay["stock_log"], receiver_bookings=sorted(req["bookings"]["probe"]),
                retarded_phase_trillionths=retarded, single_receiver_phase_trillionths=single,
                scatterer_symplectic_trillionths=scatter, arrival_taps=taps,
                marked_minus_blank_early_electric_thirds=arrivals,
                gain_squared_from_first_arrivals=gains,
                thirteen_wait_witness_electric_and_field_step_change=witness)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--collider", type=Path, required=True)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = json.dumps(acquire(args.collider), indent=2) + "\n"
    file = HERE / "native.json"
    if args.write:
        file.write_text(result, encoding="utf-8", newline="\n")
    elif json.loads(result) != json.loads(file.read_bytes()):
        raise ValueError("Signed native replay differs from the deposited acquisition")


if __name__ == "__main__":
    main()
