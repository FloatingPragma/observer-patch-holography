"""Bounds from the Universes flight tags. No repair law runs here."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import ceil, floor
from pathlib import Path
from typing import NamedTuple


# muellerberndt/universes, data/in-flight-reporters.json, raw bytes including LF.
SOURCE = "7223a1e0b1e14da16594d978346990bd50a38010"
SHA256 = "10dfa356228a3e957e7525ed32053e74d79fdeb7691e2ff4adf560003dc8fecb"
ROUTE = (12, 25, 10, 3, 10, 23, 38, 21, 8, 3, 0, 5, 12)


class Flight(NamedTuple):
    launch: int   # home 12
    intake: int   # home 8
    back: int     # home 12


GRANTS = (605, 1470, 3146, 3966)
FLIGHTS = (
    Flight(3108571, 2780391, 3108572),
    Flight(3110051, 2781141, 3110052),
    Flight(3113016, 2782638, 3113017),
    Flight(3114449, 2783358, 3114450),
)
NEXT = (3114861, 3114862)  # grant 4204, two wait arms only
WAITS = {"holdAt8": (1, 0, 1), "holdAt3": (0, 2, 1)}
OTHER = Flight(3108943, 2780577, 3108945)  # trial 820, separate preparation


# Whole level 0, seed 1541. Each row gives the two launches at 31, the
# return at 31, then the two intakes and the reply at the indicated home.
ARMS = {28: (88, 91, 95, 88, 91, 94), 18: (91, 93, 94, 114, 116, 118)}
# Conditional elapsed handling / intake separation at 18, same central timing.
CENTRAL_PAIR = "112953091/500000"
CENTRAL_ECHO = "37616213/1000000"
Q18 = {
    "equalContact": ("35616213/225906182", "35616213/225906182"),
    "euclidean": ("34163477/225906182", "34163479/225906182"),
    "terminalGram": ("35204731/225906182", "35204733/225906182"),
}


def native_ratios(home):
    """Ratios p and q if each native book advances at a constant rate."""
    start, sent, back, first, second, reply = ARMS[home]
    return Fraction(back - sent, sent - start), Fraction(reply - second, second - first)


def stretch_limit(p, q):
    """Strict upper limit on intake spacing divided by launch spacing."""
    if p <= 0 or q <= 0:
        raise ValueError("Both duration ratios must be positive")
    return min(Fraction(p, q), Fraction(1 + p, 1 + q))


def flight_sums():
    """Conditional outward plus return durations after removing remote handling."""
    pair, echo = Fraction(CENTRAL_PAIR), Fraction(CENTRAL_ECHO)
    return {name: (echo - pair * Fraction(b), echo - pair * Fraction(a))
            for name, (a, b) in Q18.items()}


def marker_gaps():
    """Open launch-delay intervals separating adjacent handling durations."""
    pair = Fraction(CENTRAL_PAIR)
    bands = sorted((pair * Fraction(a), pair * Fraction(b)) for a, b in Q18.values())
    return [(lo, hi) for (_, lo), (hi, _) in zip(bands, bands[1:])]


def marker_schedule(divisions=None):
    """Delays and strict joint error limit for an independent travelling marker.

    The direct payment service cannot perform this comparison.
    With divisions, the launcher must use whole ticks of a replayed central
    echo divided into that many equal parts. None as a result means no fit.
    """
    if divisions is not None and (type(divisions) is not int or divisions < 1):
        raise ValueError("Need a positive integer number of divisions")
    delays, margins = [], []
    for lo, hi in marker_gaps():
        delay = (lo + hi) / 2
        if divisions is not None:
            tick = Fraction(CENTRAL_ECHO) / divisions
            delay = round(delay / tick) * tick
        if not lo < delay < hi:
            return None
        delays.append(delay)
        margins.append(min(delay - lo, hi - delay))
    return tuple(delays), min(margins)


def resolution():
    """Strict stamp error limits as fractions of the true intake separation."""
    intervals = sorted((Fraction(a), Fraction(b), name) for name, (a, b) in Q18.items())
    for (_, low, first), (high, _, second) in zip(intervals, intervals[1:]):
        yield first, second, (high - low) / (2 * (2 + low + high))


def local_counts(intake_count, drift=0):
    """Inclusive reply counts for an independent free-running counter at 18.

    Drift bounds the departure from unity of the second interval's mean
    frequency divided by the first's. The starting phase is unknown.
    """
    if type(intake_count) is not int or intake_count < 1:
        raise ValueError("Need a positive integer intake count")
    if type(drift) not in (int, Fraction) or not 0 <= drift < 1:
        raise ValueError("Need exact fractional drift in [0, 1)")
    return {
        name: (floor((intake_count - 1) * Fraction(lo) * (1 - drift)),
               ceil((intake_count + 1) * Fraction(hi) * (1 + drift)))
        for name, (lo, hi) in Q18.items()
    }


def verify(raw):
    """Check all the extracted stamps against a local copy of the pinned record."""
    if sha256(raw).hexdigest() != SHA256:
        raise ValueError("Wrong flight archive SHA-256")
    data = json.loads(raw)
    arms = data["originalWholeZeroDischarge"]["twoTimedArms"]
    markers = arms["twoNewMarkers"]["forecastOnly"]
    control = arms["twoNewMarkers"]["directLinkControl"]
    if (control["returnsExamined"] != 143640
            or [control["reply11At31"][key][-1] for key in ("open", "withheld18", "stale18")]
            != [7, -1, 6]):
        raise ValueError("Direct link control differs from archive")
    if (markers["twoNewLaunchDelays"] != ["35", "177/5"]
            or markers["centralEchoUnits"] != CENTRAL_ECHO):
        raise ValueError("Marker settings differ from archive")
    example = arms["conditionalExampleWithSharedCentralAnd28Times"]
    if (example["centralPair"], example["centralEcho"]) != (CENTRAL_PAIR, CENTRAL_ECHO):
        raise ValueError("Central times differ from archive")
    if {k: tuple(v) for k, v in example["q18"].items()} != Q18:
        raise ValueError("Clock alternatives differ from archive")
    for home, expected in ARMS.items():
        row = arms["nativeReceipts"][f"31To{home}"]
        actual = (*row["31Launches"], row["31Return"], *row[f"{home}Receives"], row[f"{home}Replies"])
        if actual != expected:
            raise ValueError("Echo extract differs from archive")
    trips = data["fourFlightsOnOneRoute"]
    wait = data["witnessedWaitOnNextRoute"]
    other = data["launcher12"]
    start, end = other["issueAndReturnCredits"]
    if (tuple(trips["fromTo"]) != ROUTE
            or trips["columns"] != ["grant", "home 12 launch", "home 8 receives", "home 12 return"]
            or trips["records"] != [[g, *r] for g, r in zip(GRANTS, FLIGHTS, strict=True)]
            or tuple(wait["launcher12CreditsBothArms"]) != NEXT
            or any(tuple(wait["intakeToDepartureOrEchoLocalCredits"][k]) != v
                   for k, v in WAITS.items())
            or Flight(start, other["far8TurnCredit"], end) != OTHER):
        raise ValueError("Flight extract differs from archive")


def _pairs(rows, span):
    """Numerators before stamp errors, and separation on home 8's book."""
    if len(rows) < 2:
        raise ValueError("Need at least two flights")
    if span is not None and (type(span) not in (int, Fraction) or not 0 <= span <= 1):
        raise ValueError("Need an exact leg span in [0, 1]")
    for row in rows:
        if any(type(x) is not int for x in row) or row.launch > row.back:
            raise ValueError("Expected integer stamps and ordered endpoints")
        if span is not None and row.back != row.launch + 1:
            raise ValueError("The delay cap requires one-credit round trips")
    trim = 0 if span is None else 1 - span
    for i, j in combinations(rows, 2):
        yield j.launch - i.back + trim, j.back - i.launch - trim, j.intake - i.intake


def rate_bounds(rows, error=1, span=None):
    """Necessary and sufficient lower and upper bounds on a constant rate.

    For a variable rate, the maximum must reach the first bound and the
    minimum must be at most the second. Require separated stamp intervals.
    None allows unrestricted delays. A numeric span caps each leg separately.
    """
    if type(error) not in (int, Fraction):
        raise ValueError("Use integer or Fraction stamp tolerances")
    if error < 0:
        raise ValueError("Negative stamp tolerance")
    width = 2 * error
    pairs = list(_pairs(rows, span))
    if any(low <= width or gap <= width for low, _, gap in pairs):
        raise ValueError("Use ordered flights with separated stamp intervals")
    return (max(Fraction(low - width, gap + width) for low, _, gap in pairs),
            min(Fraction(high + width, gap - width) for _, high, gap in pairs))


def minimum_error(rows, span=None):
    """Least common per-stamp tolerance, by crossing every pair of bounds."""
    pairs = list(_pairs(rows, span))
    if any(low <= 0 or gap <= 0 for low, _, gap in pairs):
        raise ValueError("Use separated flights in increasing order")
    # Cross multiplication cancels the quadratic terms in the error.
    needed = max(Fraction(low * v - high * u, 2 * (low + high + u + v))
                 for low, _, u in pairs for _, high, v in pairs)
    error = max(Fraction(0), needed)
    rate_bounds(rows, error, span)  # check separation at the proposed minimum
    return error


def intake_window(rows, launch, back, wait=0, error=1):
    """Sharp integer window for a later intake with reported departure intake + wait.

    Allow arbitrary nonnegative transit delays. None means impossible.
    The two remote stamps may each move by the specified tolerance.
    """
    if any(type(x) is not int for x in (launch, back, wait)) or wait < 0 or back < launch:
        raise ValueError("Expected ordered integer stamps and a nonnegative integer wait")
    low, high = rate_bounds(rows, error)
    width = 2 * error
    if launch <= rows[-1].back + width:
        raise ValueError("Need a later, separated launch")
    if wait > width:
        high = min(high, Fraction(back - launch + width, wait - width))
    if low > high:
        return None
    first = ceil(max(r.intake - width + (launch - r.back - width) / high for r in rows))
    last = floor(min(r.intake + width + (back - r.launch + width) / low for r in rows)) - wait
    first = max(first, rows[-1].intake + 1)  # a fresh payment in the continuing book
    return (first, last) if first <= last else None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", type=Path)
    args = parser.parse_args()
    if args.archive:
        verify(args.archive.read_bytes())
    for home in ARMS:
        p, q = native_ratios(home)
        print("level 0 home", home, "fixed rates require spacing ratio below", stretch_limit(p, q))
    for name, bounds in flight_sums().items():
        print(name, "conditional round trip without handling", *bounds)
    for left, right, bound in resolution():
        print(left, right, "require stamp error below", bound)
    for count in (756, 757, 1245):
        print("home 18 independent counter", count, "reply ranges", local_counts(count))
    for divisions in (None, 33, 51):
        delays, margin = marker_schedule(divisions)
        print("independent route only, grid", divisions, "delays", *delays,
              "strict error limit", margin)
    for span in (0, 1):
        a, b = rate_bounds(FLIGHTS, span=span)
        print("leg span", span, "rate bounds", a, b, "least stamp error",
              minimum_error(FLIGHTS, span), "least rate ratio", max(1, a / b))
    fourth = FLIGHTS[-1]
    print("fourth intake", intake_window(FLIGHTS[:-1], fourth.launch, fourth.back))
    for arm, (wait8, _, _) in WAITS.items():
        print("4204", arm, "intake", intake_window(FLIGHTS, *NEXT, wait=wait8))
    pooled = sorted((*FLIGHTS, OTHER))
    print("if trial 820 shares both clock origins and the rate", *rate_bounds(pooled),
          "least stamp error", minimum_error(pooled))
