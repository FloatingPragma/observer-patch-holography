"""Certify a low band with its reference fixed, then predict the remote deficit."""

from dataclasses import dataclass
from math import isfinite, sqrt
from numbers import Integral

from ...reader import Band
from ..experiment import compare
from ..law import Law, hopping
from ..prepare import prepare
from ..readout import trace
from ..selection import transport_bounds
from .flat import affected, face_spread
from .flight import predict
from .law import MEAN, ORDER, Gauge, certificate, charges


ACTIVE = Gauge("electric", kappa=.00005, beta=64.)


def unblind(divergence, others, residues):
    """Remote verifier, no reference present. Omit the first weak count."""
    if (len(others) != 4 or len(residues) != 5
            or not all(isinstance(z, Integral) for z in (divergence, *others, *residues))
            or not all(n in range(5) for n in others)):
        raise ValueError("Invalid receiving report")
    answer = []
    for k in range(5):
        counts = (*others[:3], k, others[3])
        net = sum(int(p)*(int(n)-2) for p, n in zip(residues, counts, strict=True))
        if (net-int(divergence)) % ORDER == 0:
            answer.append(k)
    if not answer:
        raise ValueError("Incompatible flux and spectator counts")
    return tuple(answer)


@dataclass(frozen=True)
class Cluster:
    rank: int
    separation: float
    sine: float
    energy_error: float

    def missed(self, distance):
        return min(1., (distance+self.sine)**2)

    def receiving_error(self, coupling, distance, duration):
        """One occupation count in [0,4], against evolution within the flat subspace."""
        if min(coupling, distance, duration) < 0:
            raise ValueError("Invalid error budget")
        off = 2*self.sine + duration*coupling*distance
        back = coupling*duration*(2*self.sine + duration*coupling*distance/2)
        return min(4., 4*back + 2*off**2)


def cluster(rank, separation, coupling):
    if not (rank >= 1 and isfinite(separation) and separation > 0
            and isfinite(coupling) and coupling >= 0):
        raise ValueError("No certified separation from the other excitations")
    return Cluster(rank, separation, min(1., coupling/separation), coupling**2/separation)


@dataclass(frozen=True)
class Isolation:
    counts: tuple[int, ...]
    spread_per_face: float
    loop_floor: float
    flat_shift: float
    coupling: float
    ground: Cluster
    removed: Cluster
    frequencies: Band


def isolation(g, gauge):
    law = Law()
    if not charges(gauge.branch)[3]:
        raise ValueError("This test needs a charged weak line")
    counts = affected(g)
    cert = certificate(g, law)
    info = transport_bounds(hopping(g))
    r = cert.magnitude
    prices = [strength*r for strength, _ in law.blocks().values()]
    if cert.sectors["weak"].other_floor <= cert.sectors["weak"].gap.high:
        raise ValueError("The charged minimum may be in a different profile")
    change = face_spread(info, law, r, counts)
    barrier = gauge.beta/MEAN - 2*change
    shift = cert.edges*MEAN*gauge.kappa
    coupling = MEAN*gauge.kappa*sqrt(cert.edges/2)
    # Electric mixing also acts between flat higher states and curved
    # states. Drop the entire positive electric operator on the complement.
    gap = min(2*min(prices), barrier) - shift
    mass = law.blocks()["weak"][0]*r
    width = sqrt(mass**2 + info.norm_squared)-mass
    sea = cluster(1, gap, coupling)
    hole = cluster(2*info.homes, gap-width, coupling)
    return Isolation(counts, change, barrier, shift, coupling, sea, hole,
                     Band(mass, mass+width+sea.energy_error))


def forecast(g, gauge=ACTIVE):
    """Forecast before switching on the electric price. Remain in the prepared sign."""
    t = hopping(g)
    law = Law()
    bounds = isolation(g, gauge)
    calibration = compare(g, t, law)
    settings = prepare(g, t, law, calibration)
    measurement = calibration["blocks"]["weak"]["measurement"]
    _, _, gate = trace(calibration["erased"], calibration["absolute_error"])
    elapsed = gate.scale(80)
    step = elapsed.high
    b = transport_bounds(t).norm_squared
    initial = predict(t, b, measurement.shift, Band(0, 0))
    later = predict(t, b, measurement.shift, elapsed)
    missed = settings["missed_ground_weight"]
    ns, nh = sqrt(2*missed), 2*sqrt(missed)
    base = bounds.ground.receiving_error(bounds.coupling, ns, step)
    signal = bounds.removed.receiving_error(bounds.coupling, nh, step)
    at_start = settings["removal_error"]
    total = base + signal + at_start
    receivers = {}
    first = int(g["nb"][0, 0])
    second = int(g["nb"][first, (g["back"][0, 0]+1) % 3])
    for home in (0, first, second):
        receivers[home] = {
            "initial": initial[home] + Band(-at_start, at_start),
            "later": later[home] + Band(-total, total),
        }
    ordinary = measurement.addition
    return {
        "gauge": gauge, "isolation": bounds, "sign_source": settings["ballot_origin"],
        "calibration_error": calibration["absolute_error"], "turns": 80,
        "ramp_gates": settings["gates"], "elapsed": elapsed,
        "missed_ground": bounds.ground.missed(ns),
        "missed_band_after_success": bounds.removed.missed(nh),
        "transfer_threshold": Band(ordinary.low-bounds.removed.energy_error,
                                   ordinary.high+bounds.ground.energy_error),
        "electric_and_ramp_error": total,
        "success_probability": .5, "receivers": receivers,
    }
