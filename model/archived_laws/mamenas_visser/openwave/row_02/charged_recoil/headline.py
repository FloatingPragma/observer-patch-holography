"""Rebuild the native rotations and read every original-start recoil bank with Python alone."""

import cmath
import gzip
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
ANGLE = 2 * math.pi / 5
W = [cmath.exp(1j * ANGLE * j) for j in range(5)]
LOG = math.log(2 * 2**20 / 0.01)


def serial(obj):
    return (
        json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def raw_word(level, i):
    mask = 2**64 - 1
    x = (((2026112900 + level) ^ (i << 9)) + 11400714819323198485) & mask
    for shift, k in ((30, 13787848793156543929), (27, 10723151780598845931)):
        x = ((x ^ (x >> shift)) * k) & mask
    return (x ^ (x >> 31)) & 4095


def stocks_for(data, panel):
    c, ring = panel["cell"], panel["ring"]
    level, address = c["level"], c["cell"]
    word = raw_word(level, address)
    raw = {k: bytes.fromhex(v) for k, v in c["cell_bytes_hex"].items()}
    assert (
        word == int.from_bytes(raw["internal"][:2], "little") & 4095
        and word.bit_count() == 1
    )
    start = word.bit_length() - 1
    edges = [tuple(e) for e in data["seams"]]
    first = data["vectors"][0]
    nearest = [
        (i, j)
        for i in range(12)
        for j in range(i + 1, 12)
        if abs(math.dist(first[i], first[j]) - 2) < 1e-11
    ]
    assert set(edges) == set(nearest) and len(edges) == 30
    near = [{b if a == i else a for a, b in edges if i in (a, b)} for i in range(12)]
    pole = min(near[start])
    assert pole == panel["pole"] and ring[0] == start and set(ring) == near[pole]
    assert ring[1] == min(near[pole] & near[start])
    assert all(ring[(x + 1) % 5] in near[ring[x]] for x in range(5))
    events = []
    for phase in range(2):
        signs = int.from_bytes(
            raw["internal"][2:6] if phase == 0 else raw["internal2"][:4], "little"
        )
        for i in range(30) if phase == 0 else reversed(range(30)):
            if signs >> i & 1:
                events.append((*edges[i], edges[i]))
        for slot, peer in enumerate(c["peers"]):
            a = peer["port"]
            kij = (a, peer["peer_port"])
            if address > peer["peer_cell"]:
                kij = kij[::-1]
            bits = raw["external" if phase == 0 else "external2"][slot]
            events.extend((a, -1, kij) for h in range(4) if bits >> h & 1)
    result = []
    for port in ring:
        sector = int(port == start)
        xs = data["vectors"][sector]
        v = [1.0, 0.0, 0.0]
        for a, b, (j, k) in events:
            if port not in (a, b):
                continue
            u, z = xs[j], xs[k]
            rot = [
                -math.pi / 5 * (math.sqrt(2) * (x + y) / 4 + t / 4)
                for x, y, t in zip(u, z, cross(u, z))
            ]
            ang = math.sqrt(dot(rot, rot))
            if ang:
                n = [x / ang for x in rot]
                cosine = math.cos(ang)
                v = [
                    cosine * x + math.sin(ang) * y + (1 - cosine) * dot(n, v) * z
                    for x, y, z in zip(v, cross(n, v), n)
                ]
        assert abs(dot(v, v) - 1) < 2e-12
        result.append(v + [0.0] * 3 if sector == 0 else [0.0] * 3 + v)
    return result


def first_sign(stocks, r):
    # Matrix element between the two literal translated five-stock products.
    # Only the translated placement with the mark on the exchanged site can contribute.
    amp = [(1 + w) * w ** (-r) / math.sqrt(10) for w in W]
    out = []
    for e in range(5):
        swap = list(range(5))
        u = (e + 1) % 5
        swap[e], swap[u] = swap[u], swap[e]
        for h in (1, -1):
            for i, j in enumerate(swap):
                matrix = math.prod(
                    dot(stocks[(k - i) % 5], stocks[(swap[k] - j) % 5])
                    for k in range(5)
                )
                real = (amp[i].conjugate() * amp[j]).real
                out.append(
                    (abs(amp[i]) ** 2 + abs(amp[j]) ** 2 + 2 * h * real * matrix) / 20
                )
    return out


def images(name, r, t):
    if name == "native":
        contrast = (0.8 + 0.2 * math.cos(ANGLE)) ** t
        phase = 0
    else:
        contrast = 1
        phase = t * (math.cos(ANGLE * r) - math.cos(ANGLE * (1 - r))) / 2
    return [(1 + contrast * math.cos(j * ANGLE - phase)) / 5 for j in range(5)]


def close_count(k, n, p):
    if type(k) is not int or not 0 <= k <= n or not -2e-12 <= p <= 1 + 2e-12:
        raise ValueError("Invalid original-start event")
    if abs(p) < 1e-14:
        assert k == 0
    elif abs(1 - p) < 1e-14:
        assert k == n
    else:
        assert abs(k - n * p) <= math.sqrt(2 * n * p * (1 - p) * LOG) + 2 * LOG / 3


def radius(n, extent):
    return extent * math.sqrt(LOG / (2 * n))


def analyze(data):
    n = data["starts"]
    assert n == 2**21 and data["ages"] == [0, 1, 2, 4, 8]
    donors = {
        f"{level}/{i}/{raw_word(level, i).bit_length() - 1}"
        for level in (12, 13)
        for i in range(4096)
        if raw_word(level, i).bit_count() == 1
    }
    assert len(donors) == 18 and data["panels"].keys() == donors
    total = refused = transferred = 0
    summary_rows = {}
    max_native_y = max_native_radius = max_calibration = 0.0
    max_native_sign_lower = 0.0
    use_comparison = []
    for key, d in data["panels"].items():
        stocks = stocks_for(data, d)
        tables = [first_sign(stocks, r) for r in range(5)]
        strongest = []
        assert len(d["readings"]) == 24 and len(d["blank"]) == 2
        for lab, blank in enumerate(d["blank"]):
            assert blank == [n, 0, 0, 0, 0]
            total += n
            signs = {}
            phase_levers = {}
            for pulse in (0, 1):
                for arm in (
                    "momentum",
                    "first_sign",
                    *(
                        f"{a}/{t}"
                        for a in ("native", "reference")
                        for t in data["ages"]
                    ),
                ):
                    h = d["readings"][f"{pulse}/{arm}"][lab]
                    size = 50 if arm == "first_sign" else 5
                    assert len(h) == 1 + 5 * size and sum(h) == n
                    close_count(h[0], n, 3 / 5)
                    total += n
                    refused += h[0]
                    for r in range(5):
                        bank = h[1 + r * size : 1 + (r + 1) * size]
                        rate = ((9 if r == 0 else 4) / 25) if pulse else int(r == 0)
                        if arm == "first_sign":
                            predicted = tables[r]
                        elif arm == "momentum":
                            predicted = [
                                0.5 if (m + r) % 5 in (0, 1) else 0 for m in range(5)
                            ]
                        else:
                            name, t = arm.split("/")
                            predicted = images(name, r, int(t))
                        assert abs(sum(predicted) - 1) < 2e-12
                        for cnt, p in zip(bank, predicted):
                            close_count(cnt, n, 2 * rate * p / 5)
                        if rate == 0:
                            continue
                        accepted = sum(bank)
                        close_count(accepted, n, 2 * rate / 5)
                        if pulse and arm == "momentum":
                            if r:
                                transferred += accepted
                        if pulse and arm == "first_sign":
                            for e in range(5):
                                group = bank[10 * e : 10 * e + 10]
                                signs[r, e] = (
                                    sum(group[5:]) / sum(group),
                                    radius(sum(group), 1),
                                )
                        if pulse and arm.startswith(("native/", "reference/")):
                            phasor = 2 * sum(c * z for c, z in zip(bank, W)) / accepted
                            want = 2 * sum(c * z for c, z in zip(predicted, W))
                            interval = radius(accepted, 4)
                            assert (
                                max(
                                    abs((phasor - want).real), abs((phasor - want).imag)
                                )
                                <= interval
                            )
                            if arm.startswith("native/"):
                                max_native_y = max(max_native_y, abs(phasor.imag))
                                max_native_radius = max(max_native_radius, interval)
                            else:
                                max_calibration = max(
                                    max_calibration, abs((phasor - want).imag)
                                )
                            if r in (0, 1) and arm == "reference/2":
                                phase_levers[r] = (phasor.imag, interval)
            a, da = phase_levers[0]
            b, db = phase_levers[1]
            use_comparison.append(a - b - da - db)
            bounds = [
                abs(signs[r, e][0] - signs[s, e][0]) - signs[r, e][1] - signs[s, e][1]
                for e in range(5)
                for r in range(5)
                for s in range(r)
            ]
            strongest.append(max(bounds))
        summary_rows[key] = {"first_native_sign_lower": strongest}
        max_native_sign_lower = max(max_native_sign_lower, *strongest)
    both = sum(min(v["first_native_sign_lower"]) > 0 for v in summary_rows.values())
    return {
        "summary": {
            "sources": len(donors),
            "original_starts": total,
            "aperture_refusals": refused,
            "momentum_bank_nonzero_probe_recoils": transferred,
            "native_grating_max_abs_sine": max_native_y,
            "largest_simultaneous_quadrature_radius": max_native_radius,
            "reference_max_abs_sine_residual": max_calibration,
            "reference_min_phase_contrast_lower": min(use_comparison),
            "sources_two_stations_detect_native_sign_dependence": both,
            "greatest_within_edge_native_sign_difference_lower": max_native_sign_lower,
        },
        "sources": summary_rows,
    }


if __name__ == "__main__":
    d = json.loads(gzip.decompress((HERE / "counts.json.gz").read_bytes()))
    result = analyze(d)
    if result != json.loads((HERE / "results.json").read_bytes()):
        raise ValueError("Bounded recoil readout changed")
    print(result["summary"])
