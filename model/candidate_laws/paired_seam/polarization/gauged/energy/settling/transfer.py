"""Compare an occupation transfer with the signed flux, with no external charge."""

from dataclasses import dataclass
from math import ceil, hypot, log, pi, sin, sqrt

from ...law import ORDER, charges, prices
from .words import FULL, STRENGTH


CHECKS = 2**25


@dataclass(frozen=True)
class Pair:
    amplitude: float
    gap: float

    def ideal(self, duration):
        frequency = hypot(self.amplitude, self.gap/2)
        return (self.amplitude*sin(duration*frequency)/frequency)**2


def block(net, repair, magnitude, x, y, component, target_spin=0):
    """Exact compression to a filled word and one transfer on a retained link."""
    if (magnitude not in (2, 3) or component not in range(5) or target_spin not in (0, 1)
            or not 0 <= repair.coupling <= 1/256):
        raise ValueError("Outside the checked release")
    slot = tuple(net.neighbours[x]).index(y)
    power = net.weight[x, slot, 0, target_spin]
    v = net.weight[y, :, target_spin, :].sum()
    diagonal = net.on_site[y, target_spin]
    charge = charges(repair.branch)[component]
    price = prices()[charge % ORDER]
    m = magnitude*STRENGTH[2*component]
    total = magnitude*FULL
    lam = repair.coupling
    amplitude = sqrt(power)*(1+lam*(2*total-(2*m+price)/3))
    gap = (2*m*(1+lam*(2*total-2*m/3)) + price*(1+lam*(2*total-4*m/3))
           + lam*(diagonal+2*(v-power)/3))
    return Pair(amplitude, float(gap))


def forecast(report, x, y, homes, *, checks=CHECKS, risk=.01):
    """Positive floor for all five channels before opening any transfer or flux report."""
    if (type(checks) is not int or checks < 1 or not 0 < risk < 1 or homes <= 0):
        raise ValueError("Invalid transfer budget")
    spin = next(c["spin_power_in_steps"][0] for c in report["contacts"] if c["edge"] == (x, y))
    # Two local ticks at the receiver. The supplied step is 1/2 in transport units.
    gate = report["ticks_in_step_units"][y].scale(2)
    if gate.low <= 0 or gate.high*100 >= pi/2 or spin.low <= 0:
        raise ValueError("Unresolved link or exposure")
    ideal = 2*sqrt(spin.low)*gate.low/pi
    leakage = (2*gate.high)**2*10000*homes/checks
    floor = max(0., ideal-leakage)**2
    return {"edge": (x, y), "ticks": 2, "step_duration": gate, "checks": checks,
            "amplitude_error": leakage, "probability_lower": floor,
            "trials_per_component": ceil(log(5/risk)/floor) if floor else None,
            "risk": risk}


def predict(net, final, repair, report, x, y, receiver_tick, *, checks=CHECKS):
    if len(set(final)) != 1 or not len(final) == len(net.neighbours):
        raise ValueError("Need the complete uniform preparation")
    m = abs(final[x].counter)
    result = forecast(report, x, y, len(final), checks=checks)
    if not result["step_duration"].low <= receiver_tick <= result["step_duration"].high:
        raise ValueError("The two-tick exposure misses the calibration")
    rows = []
    for j in range(5):
        pair = block(net, repair, m, x, y, j)
        ideal = pair.ideal(2*receiver_tick)
        lower = max(0., sqrt(ideal)-result["amplitude_error"])**2
        if lower < result["probability_lower"]:
            raise ArithmeticError("Contact violates the promised floor")
        rows.append({"component": j, "expected_residue": charges(repair.branch)[j],
                     "amplitude": pair.amplitude, "gap": pair.gap, "ideal": ideal,
                     "joint_lower": lower})
    return dict(result, predictions=rows)


def decode(records):
    """Tuples give loss at x, gain at y and signed inflow at x and y, or a failed check."""
    inferred = None
    matches = failed = stayed = 0
    for row in records:
        if row is None:
            failed += 1
            continue
        loss, gain, left, right = row
        if (loss != gain or loss not in (0, 1) or (left+right) % ORDER
                or (not loss and right % ORDER)):
            raise ValueError("Inconsistent reciprocal reports")
        if not loss:
            stayed += 1
            continue
        p = (right+ORDER//2) % ORDER-ORDER//2
        if inferred is not None and p != inferred:
            raise ValueError("A single coupling is excluded")
        inferred = p
        matches += 1
    return {"coupling": inferred, "transfers": matches, "stayed": stayed, "failed": failed}
