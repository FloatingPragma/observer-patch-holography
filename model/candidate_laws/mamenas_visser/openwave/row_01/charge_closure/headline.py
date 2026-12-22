"""Decode two independent observer banks using only the Python standard library."""
import cmath
from collections import Counter
import gzip
import json
import math
from pathlib import Path


ALPHA = 0.01
BOUND_BUDGET = 131072
HERE = Path(__file__).resolve().parent


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y*w-z*v, z*u-x*w, x*v-y*u)


def norm(a):
    return math.sqrt(dot(a, a))


def unit(a):
    length = norm(a)
    if length < 1e-12:
        raise ValueError("no resolved direction")
    return tuple(x/length for x in a)


def spherical_amplitude(a, b, c):
    return complex(1 + dot(a,b) + dot(b,c) + dot(c,a), dot(a,cross(b,c))) / 4


def branch_arc(z, radius):
    if abs(z) <= radius:
        return None
    center, half = cmath.phase(z), math.asin(radius/abs(z))
    if abs(center)+half >= math.pi:
        return None
    return (center-half, center+half)


def turns(arcs, indices, *, closed):
    selected = [arcs[i] for i in indices]
    if any(arc is None for arc in selected):
        return {"interval": None, "integer": None}
    lo = math.fsum(arc[0] for arc in selected)/math.tau - 1e-11
    hi = math.fsum(arc[1] for arc in selected)/math.tau + 1e-11
    value = math.ceil(lo) if closed and math.ceil(lo) == math.floor(hi) else None
    return {"interval": [lo, hi], "integer": value}


def check_surface(faces, cap):
    def residual(selected):
        balance = Counter()
        for i in selected:
            a,b,c = faces[i]
            for s,t in ((a,b), (b,c), (c,a)):
                balance[tuple(sorted((s,t)))] += 1 if s < t else -1
        return {edge: count for edge, count in balance.items() if count}

    covered = range(len(faces))
    if len(faces) != 20 or residual(covered) or not residual(cap):
        raise ValueError("expected the archived closed oriented cell and open cap")
    if len(set(cap)) != 10 or not set(cap) <= set(covered):
        raise ValueError("invalid open-cap indices")


def midpoint_refinement(axes, faces):
    """Find the first shared-midpoint mesh whose subfaces need no phase wrapping."""
    vertices, faces = list(axes), list(faces)
    for level in range(5):
        small = [spherical_amplitude(*(vertices[i] for i in face)) for face in faces]
        if any(abs(z) < 1e-12 for z in small):
            return None
        if max(abs(cmath.phase(z)) for z in small) < math.pi/2 - 1e-10:
            return {"level": level, "winding": round(math.fsum(cmath.phase(z*z) for z in small)/math.tau)}
        if level == 4:
            break
        cache = {}

        def midpoint(i, j):
            edge = tuple(sorted((i,j)))
            if edge not in cache:
                direction = tuple(x+y for x,y in zip(vertices[i], vertices[j]))
                cache[edge] = len(vertices)
                vertices.append(unit(direction))
            return cache[edge]

        children = []
        for a,b,c in faces:
            ab,bc,ca = midpoint(a,b),midpoint(b,c),midpoint(c,a)
            children.extend(((a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)))
        faces = children
    return None


def signed_error(trials):
    return math.sqrt(2*math.log(2*BOUND_BUDGET/ALPHA)/trials)


def signed_mean(counts):
    if any(type(n) is not int or n < 0 for n in counts) or sum(counts) <= 0:
        raise ValueError("invalid detector bank")
    return (counts[0]-counts[-1])/sum(counts)


def purity_minus_upper(counts):
    signed_mean(counts)
    if counts[1] == 0:
        return -math.expm1(math.log(ALPHA/BOUND_BUDGET)/sum(counts))
    return min(1., counts[1]/sum(counts) + signed_error(sum(counts))/2)


def measured_directions(spin):
    means, direction_error = [], []
    for triad in spin:
        m = tuple(signed_mean(bank) for bank in triad)
        means.append(m)
        box = norm([signed_error(sum(bank)) for bank in triad])
        direction_error.append(2*box/norm(m) if norm(m)>box else math.inf)
    axes = [unit(m) for m in means] if all(math.isfinite(e) for e in direction_error) else None
    return axes, direction_error, min(map(norm, means))


def decode(packet, faces, cap):
    complement = sorted(set(range(len(faces)))-set(cap))
    axes, direction_error, min_length = measured_directions(packet["spin"])
    self_swap = [purity_minus_upper(bank) for bank in packet["self_swap"]]
    direct, side, residuals = [], [], []
    for (i,j,k), pair in zip(faces, packet["cyclic"], strict=True):
        observed = complex(*(signed_mean(bank) for bank in pair))
        count_radius = norm([signed_error(sum(bank)) for bank in pair])
        purity_radius = 4*(self_swap[i]+self_swap[j]+self_swap[k])
        direct.append(branch_arc(observed, count_radius + purity_radius + 1e-12))
        if axes is None:
            side.append(None)
            continue
        z = spherical_amplitude(axes[i],axes[j],axes[k])
        # Three dot products count each direction twice. The determinant counts
        # each once. Sum the bounds on both quadratures by the triangle inequality.
        radius = 0.75*(direction_error[i]+direction_error[j]+direction_error[k])+1e-12
        side.append(branch_arc(z, radius))
        residuals.append(abs(observed-z*z)/(count_radius+(2*abs(z)+radius)*radius+1e-12))

    cap_read = [turns(side, region, closed=False)["interval"] for region in (cap, complement)]
    phase = turns(direct, range(len(faces)), closed=True)
    degree = turns(side, range(len(faces)), closed=True)
    midpoint = None
    if axes is not None and degree["integer"] is not None:
        midpoint = midpoint_refinement(axes, faces)
        if midpoint is not None and midpoint["winding"] != 2*degree["integer"]:
            raise ValueError("midpoint central reconstruction disagrees with certified lift")
    return {
        "word": packet["word"], "station": packet["station"],
        "arm": packet["arm"], "visit": packet["visit"],
        "axis_degree": degree, "cyclic_winding": phase, "open_caps": cap_read,
        "refined_directions": midpoint,
        "max_square_residual_in_error_radii": max(residuals, default=None),
        "min_polarization_length": min_length,
    }


def summarize(raw):
    faces, cap = raw["faces"], raw["open_cap"]
    check_surface(faces, cap)
    packets = raw["packets"]
    if not packets or len(packets)*100 > BOUND_BUDGET:
        raise ValueError("simultaneous error budget exceeded or empty experiment")
    seen, trials, outcomes = set(), Counter(), []
    for p in packets:
        key = (p["word"],p["visit"],p["arm"],p["station"])
        if key in seen:
            raise ValueError("duplicate release")
        seen.add(key)
        if len(p["spin"]) != 12 or len(p["cyclic"]) != 20 or len(p["self_swap"]) != 12:
            raise ValueError("incomplete station")
        spin_shots = 2**40 if p["arm"].startswith("native") and 22<=p["visit"]<=28 else 2**27
        for triad in p["spin"]:
            if len(triad) != 3 or any(len(bank) != 3 or sum(bank)!=spin_shots for bank in triad):
                raise ValueError("incomplete component panel")
            trials["spin"] += sum(map(sum,triad))
        for pair in p["cyclic"]:
            if len(pair) != 2 or any(len(bank) != 2 or sum(bank)!=2**27 for bank in pair):
                raise ValueError("incomplete cyclic panel")
            trials["cyclic"] += sum(map(sum,pair))
        for bank in p["self_swap"]:
            if len(bank) != 2 or sum(bank)!=2**24:
                raise ValueError("incomplete self-SWAP")
            trials["self_swap"] += sum(bank)
        outcomes.append(decode(p, faces, cap))
    if raw.get("schema") == "mv-ow01-axis-and-cycle-v1":
        expected = set()
        for word in (731011,731012):
            for station in (910401,910402):
                expected.update((word,t,"native_plus",station) for t in range(91))
                for arm in ("native_minus","without_commutator"):
                    expected.update((word,t,arm,station) for t in (0,20,21,22,28,29,30,90))
                expected.update((word,0,arm,station) for arm in ("supplied_unit","uniform_linear"))
        if seen != expected:
            raise ValueError("archive panel differs from the design")
    return {"confidence": 1-ALPHA, "maximum_bounds": BOUND_BUDGET,
            "bounds_allocated": len(packets)*100, "trials": dict(trials), "readings": outcomes}


def load_counts(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def same_readout(found, expected):
    if type(found) is not type(expected):
        return False
    if isinstance(found, dict):
        return found.keys() == expected.keys() and all(same_readout(v,expected[k]) for k,v in found.items())
    if isinstance(found, list):
        return len(found) == len(expected) and all(same_readout(a,b) for a,b in zip(found,expected))
    if isinstance(found, float):
        return math.isclose(found,expected,rel_tol=2e-11,abs_tol=2e-11)
    return found == expected


if __name__ == "__main__":
    result = summarize(load_counts(HERE/"counts.json.gz"))
    expected = json.loads((HERE/"results.json").read_text())
    if not same_readout(result, expected):
        raise SystemExit("the count replay differs from the published reading")
    native = [r for r in result["readings"] if r["arm"] == "native_plus" and r["station"] == 910401]
    for word in sorted({r["word"] for r in native}):
        timeline = [r for r in native if r["word"] == word]
        for tick in (0,21,22,28,29,90):
            r = next(x for x in timeline if x["visit"] == tick)
            print(word, tick, "cyclic", r["cyclic_winding"]["integer"],
                  "degree", r["axis_degree"]["integer"], "refined", r["refined_directions"])
