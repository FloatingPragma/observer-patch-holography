"""Coherent release with all twelve measured source bonds and six ring bonds."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import factorial, isqrt
from pathlib import Path

from tools.strict_json import load as read_json
from ....electric import repair_terms, swap_term
from ..rim_capacity.acquire import BIRTHS, GUARD, KAPPA, MANIFESTS, PRIVATE, SHARED, load
from ..source_force.measure import ring_at


HERE = Path(__file__).resolve().parent
SURVEY = HERE.parent / "source_force" / "readings.json"
RING_LENGTH = 6
POINTER_BASE = 32


def require(test, message):
    if not test:
        raise ValueError(message)


@cache
def enrolled_source():
    """Reconstruct the oriented circuit from the independent deposited survey."""
    wide = read_json(HERE.parent / "instrumented_survey/wide-readings.json")
    native = read_json(HERE.parent / "agreed_records/receipt.json")
    archive = wide["archive"]
    cuts = {f"level202-r{r}": digest for r,digest in wide["manifests"].items()}
    require(wide["release"] == native["release"] == "20261203-electric-seams-v1"
            and cuts == native["manifests"] == MANIFESTS
            and wide["replay"]["native"]["kernel_sha256"] == native["wasm_sha256"]
            and wide["replay"]["native"]["electric_reader_sha256"] == native["collider_electric_reader_sha256"],
            "The source and survey have different release or kernel ancestry")
    owners = archive["owners"]
    mouth = native["exterior_witness"]
    require(owners == native["owners"] and archive["outside"][0] == mouth
            and owners[3] == native["shared_guard"] == GUARD and owners[-1] == native["private_guard"] == PRIVATE
            and tuple(map(tuple, archive["primary_pairs"])) == SHARED
            and tuple(map(tuple, archive["birth_pairs"])) == BIRTHS,
            "Different primary source owners, witness or repair order")
    for shared in (0,1):
        require([0,2,0,shared,2,1] in archive["primary_openings"], "Unenrolled source opening")
    peers = defaultdict(dict)
    for a,b in archive["edges"]:
        peers[a][b] = b
        peers[b][a] = a
    ring = list(ring_at(mouth, owners, peers.__getitem__))
    bonds = sorted({tuple(sorted((a,b))) for a in owners for b in peers[a]})
    contact = tuple(sorted((GUARD,mouth)))
    require(len(ring) == len(set(ring)) == 6 and len(bonds) == 12
            and [bond for bond in bonds if set(ring).intersection(bond)] == [contact],
            "The enrolled source does not have the measured six-site, single-contact circuit")
    return wide, ring, bonds, contact


def verify_booking(force):
    wide, ring, bonds, contact = enrolled_source()
    require(force["manifests"] == MANIFESTS
            and force["native_primary_kernel_sha256"] == wide["replay"]["native"]["kernel_sha256"]
            and force["source_owners"] == wide["archive"]["owners"] and force["exterior_ring"] == ring
            and list(map(tuple, force["source_bonds"])) == bonds and tuple(force["contact"]) == contact,
            "Material booking differs from the independently enrolled circuit or primary kernel")
    return wide


def prepare(survey, tag, guard, *, private=4):
    """Keep the coherences inside each orthogonal primary collar record."""
    wide = verify_booking(survey)
    require(tag in (0,4) and guard in (0,4) and private in (0,4),
            "The neutral recoil preparation requires a vacancy or an upper single")
    require([0,2,0,load(guard),2,load(private)] in wide["archive"]["primary_openings"],
            "Unenrolled source opening")
    ring = survey["exterior_ring"]
    source = survey["source_owners"]
    bonds = [tuple(e) for e in survey["source_bonds"]]
    circuit = [tuple(sorted((a, b))) for a, b in zip(ring, ring[1:] + ring[:1], strict=True)]
    edges = bonds + circuit
    sites = ring + sorted({a for e in bonds for a in e} - set(ring))
    medium = 4 - tag
    opening = dict.fromkeys(sites, 4)
    opening.update(zip(source, [0, 6, 0, guard, 6, private], strict=True))
    opening.update(dict.fromkeys(ring, medium))
    branches = [(opening, [0]*len(edges), (), Q(1))]
    for a, b in SHARED:
        e = edges.index(tuple(sorted((a, b))))
        orientation = 1 if a < b else -1
        out = []
        for stocks, flux, records, amplitude in branches:
            for term in repair_terms(stocks[a], stocks[b], orientation*flux[e]):
                updated = flux.copy()
                updated[e] = orientation*term.flux
                collars = records if term.collar is None else records + (term.collar,)
                out.append((stocks | {a:term.left, b:term.right}, updated, collars,
                            amplitude*term.amplitude))
        branches = out
    by_record = defaultdict(dict)
    for stocks, flux, record, amplitude in branches:
        require(set(stocks.values()) <= {0, 4, 5} and all(f % 3 == 0 for f in flux),
                "Release left the prepared charge sector")
        # Label 0 is the vacancy and 5 the charged single. Every remaining
        # stock is label 4. Each seam field is stored in units of e.
        charged = sum(1 << i for i, a in enumerate(sites) if stocks[a] == 5)
        pointer = sum((POINTER_BASE//2 + f//3)*POINTER_BASE**e for e,f in enumerate(flux))
        for launch in (ring[0], ring[1]):
            vacancy = sum(1 << i for i,a in enumerate(sites) if (tag if a == launch else stocks[a]) == 0)
            key = vacancy, charged, pointer
            require(key not in by_record[record], "Two prepared histories have the same record")
            by_record[record][key] = Q(amplitude)
    sectors = list(by_record.values())
    require(len(sectors) == 4 and all(s == sectors[0] for s in sectors),
            "The four primary collar outcomes have different conditional preparations")
    require(len(sectors[0]) == 8 and all(abs(4*v) == 1 for v in sectors[0].values()),
            "Unexpected postbirth or standing-packet amplitudes")
    wave = {key: int(4*v) for key,v in sectors[0].items()}
    links = [(1 << sites.index(a), 1 << sites.index(b), POINTER_BASE**e) for e,(a,b) in enumerate(edges)]
    return wave, links


def action(wave, links, kappa, center):
    """Apply 2H-center with no occupation or pointer truncation on reached records."""
    out = defaultdict(int)
    for (vacancy, charged, flux), amplitude in wave.items():
        diagonal = -center
        for a,b,stride in links:
            a0, b0 = bool(vacancy & a), bool(vacancy & b)
            a5, b5 = bool(charged & a), bool(charged & b)
            if a0 == b0 and a5 == b5:
                continue
            diagonal += 1 + (2*kappa if a0 != b0 else 0)
            pair = a | b
            other = (vacancy ^ pair if a0 != b0 else vacancy,
                     charged ^ pair if a5 != b5 else charged,
                     flux + (a5 - b5)*stride)
            out[other] -= amplitude
        out[vacancy, charged, flux] += diagonal*amplitude
    return {key:v for key,v in out.items() if v}


def calibration():
    for a in (0,4,5):
        for b in (0,4,5):
            term = swap_term(a,b,0)
            require((term.left, term.right, term.flux) == (b,a,3*((a == 5)-(b == 5))) and
                    (load(a)-load(b))**2 == ((a == 0) != (b == 0)),
                    "Compiled exchange or load cost differs from the native law")


def powers(wave, links, kappa, degree):
    require(0 < degree < POINTER_BASE//2-2, "Uncertified pointer range")
    first = action(wave, links, kappa, 0)
    center = round(Q(sum(v*first.get(k,0) for k,v in wave.items()), len(wave)))
    bank = [wave]
    for _ in range(degree):
        bank.append(action(bank[-1], links, kappa, center))
    return center, bank


def environment(key, tag):
    vacancy, charged, pointer = key
    ring = (1 << RING_LENGTH)-1
    positions = vacancy & ring if tag == 0 else (~vacancy & ring)
    if charged & ring or positions.bit_count() != 1:
        return None
    return positions.bit_length()-1, (vacancy & ~ring, charged, pointer)


def stock_at(key, site):
    vacancy, charged, _ = key
    return 0 if vacancy & site else (5 if charged & site else 4)


def exchanged(key, link):
    vacancy, charged, flux = key
    a, b, stride = link
    left, right = stock_at(key, a), stock_at(key, b)
    pair = a | b
    return (vacancy ^ pair if (left == 0) != (right == 0) else vacancy,
            charged ^ pair if (left == 5) != (right == 5) else charged,
            flux + ((left == 5) - (right == 5))*stride)


def finite_read(bank, tag, t, mouth_link=None):
    """Integer Gaussian amplitudes for the Taylor polynomial and a unitary norm bound."""
    n = len(bank)-2
    q, p = t.denominator*2, t.numerator
    denom = factorial(n)*q**n
    wave = defaultdict(lambda: [0,0])
    for k in range(n+1):
        scale = (factorial(n)//factorial(k)) * q**(n-k)*p**k * (1 if k % 4 in (0,3) else -1)
        for key, v in bank[k].items():
            wave[key][k % 2] += scale*v
    normalization = 8*denom**2
    # ||exp(-itH)v - sum_0^n|| <= ||(2H-center)^(n+1)v|| (t/2)^(n+1)/(n+1)!.
    # Divide by sqrt(8) for the normalized standing packet.
    sq = Q(sum(v*v for v in bank[-1].values()),8)
    ceilnorm = isqrt(sq.numerator//sq.denominator)
    if ceilnorm**2 < sq:
        ceilnorm += 1
    delta = Q(ceilnorm, factorial(n+1))*(t/2)**(n+1)
    error = delta*(2+delta)
    loc = [0]*6
    misses = 0
    local_tag = [0]*RING_LENGTH
    inclusive_y = 0
    pairs = [dict(), dict()]
    for key, (x,y) in wave.items():
        prob = x*x+y*y
        if mouth_link is not None:
            for j in range(RING_LENGTH):
                if stock_at(key, 1 << j) == tag:
                    local_tag[j] += prob
            if stock_at(key, 1) == tag and stock_at(key, 2) != tag:
                u, v = wave.get(exchanged(key, mouth_link), (0,0))
                inclusive_y += 2*(x*v-y*u)
        marked = environment(key,tag)
        if marked is None:
            misses += prob
        else:
            j, env = marked
            loc[j] += prob
            if j < 2:
                pairs[j][env] = x,y
    signed = 0
    for k,(x,y) in pairs[0].items():
        u,v = pairs[1].get(k,(0,0))
        signed += 2*(x*v-y*u)
    records = [*loc, misses, signed]
    if mouth_link is not None:
        records.extend([*local_tag, inclusive_y])
    return [Q(v,normalization) for v in records], error


def phase_jet(bank, tag, degree=3):
    """Coefficients of Y(t) = 2 Im sum_e conj(psi_0,e) psi_1,e."""
    arms = []
    for wave in bank[:degree+1]:
        buckets = [dict(),dict()]
        for key,v in wave.items():
            obs = environment(key, tag)
            if obs is not None and obs[0] < 2:
                buckets[obs[0]][obs[1]] = v
        arms.append(buckets)
    coefs = []
    for n in range(degree+1):
        value = Q(0)
        for j in range(n+1):
            k = n-j
            imag = (0,1,0,-1)[(j-k) % 4]
            dot = sum(v*arms[k][1].get(env,0) for env,v in arms[j][0].items())
            value += Q(2*imag*dot,8*(2**n)*factorial(j)*factorial(k))
        coefs.append(value)
    return coefs


def stock_jets(bank, tag, mouth_link, degree):
    """Local tag projectors and twice the directed tag current, in every ring sector."""
    out = []
    for order in range(degree+1):
        coeff = [Q(0)]*7
        for j in range(order+1):
            k = order-j
            denominator = 8*2**order*factorial(j)*factorial(k)
            real = (1,0,-1,0)[(j-k) % 4]
            imag = (0,1,0,-1)[(j-k) % 4]
            dots = [0]*7
            for key, v in bank[j].items():
                if real:
                    product = v*bank[k].get(key,0)
                    for site in range(RING_LENGTH):
                        if stock_at(key, 1 << site) == tag:
                            dots[site] += product*real
                elif stock_at(key, 1) == tag and stock_at(key, 2) != tag:
                    dots[6] += 2*imag*v*bank[k].get(exchanged(key,mouth_link),0)
            for idx, dot in enumerate(dots):
                coeff[idx] += Q(dot,denominator)
        out.append(coeff)
    return list(map(list,zip(*out,strict=True)))
