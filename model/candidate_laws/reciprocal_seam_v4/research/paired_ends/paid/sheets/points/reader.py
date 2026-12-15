"""Inference from meter marks, arm bits and a finite surface address book."""

from dataclasses import dataclass
from math import cos, log, pi, sin, sqrt

import numpy as np

from ...read import Unresolved, intersects
from .. import bench, reader
from . import GRID, LIMIT, OFFERS, Q, SIZE, T, TAPS

LOG = log(2*2**28/.01)
SIGNS = np.array([-1., 1.])
EDGE = 1/GRID+bench.WIDTH
X, XX, XXX, Y, XY, ZERO = (1, 0), (2, 0), (3, 0), (0, 1), (1, 1), (0, 0)


@dataclass(frozen=True)
class Peak:
    work: np.ndarray
    rate: np.ndarray
    arm: dict


def span(value, radius):
    return value+SIGNS*radius


def binomial(hits):
    return np.clip(sqrt(hits/OFFERS)+SIGNS*sqrt(LOG/OFFERS), 0, 1)**2


def regions(data):
    table = np.asarray(data["lines"])
    if (table.ndim != 2 or table.shape[1] != 2+2*len(TAPS)
            or not len(table) or table.dtype.kind != "i" or np.min(table) < 0
            or np.max(table) > OFFERS or table[0, 0] == 0
            or table[-1, 0] > LIMIT*GRID or np.min(np.diff(table[:, 0]), initial=1) < 1
            or np.any(~table[:, 1:].any(axis=1))):
        raise ValueError("Malformed meter marks")
    for j, name in enumerate(("local", *TAPS)):
        rest = data["other"][name]
        entries = table[:, max(1, 2*j):2*j+2]
        if (len(rest) != 2 or any(type(i) is not int or i < 0 for i in rest)
                or sum(map(int, entries.ravel()))+sum(rest) != OFFERS):
            raise ValueError("Offer count mismatch")
    return np.split(table, np.flatnonzero(np.diff(table[:, 0]) > 1)+1)


def resolve(group):
    """Use only isolated, unclipped responses for the fit."""
    if len(group) > 4 or group[-1, 0] == LIMIT*GRID:
        raise Unresolved("Mixed or truncated response")
    n = group[:, 1].sum()
    if not n:
        raise Unresolved("Missing single-address counts")
    # Centre the marks before multiplication, including for large counts.
    first = group[0, 0]
    offset = np.average(group[:, 0]-first, weights=group[:, 1])
    work = span((first+offset)/GRID, EDGE*sqrt(2*LOG/n)+1e-11)
    arm = {}
    for j, name in enumerate(TAPS, 1):
        a, b = group[:, 2*j:2*j+2].sum(axis=0)
        if a+b == 0:
            raise Unresolved("No arm counts")
        arm[name] = np.clip(span((a-b)/(a+b), sqrt(2*LOG/(a+b))+1e-11), -1, 1)
    return Peak(work, binomial(n), arm)


def label(peak):
    """Resolve small surface harmonics up to simultaneous reversal."""
    def axis(tap):
        choices = [i for i in range(20) if tap[0] <= cos(64*Q*i) <= tap[1]]
        if len(choices) != 1 or choices[0] > 3:
            raise Unresolved("Outside small harmonics")
        return choices[0]

    x, y = axis(peak.arm["x"]), axis(peak.arm["y"])
    lo, hi = peak.arm["diagonal"]
    matches = [j for j in ((y, -y) if x*y else (y,)) if lo <= cos(256*Q*(x+j)) <= hi]
    if len(matches) != 1:
        raise Unresolved("Ambiguous diagonal")
    return x, matches[0]


def peaks(data):
    found, ignored = {}, 0
    for group in regions(data):
        try:
            peak = resolve(group)
            key = label(peak)
        except Unresolved:
            ignored += 1
            continue
        found.setdefault(key, []).append(peak)
    return found, ignored


def line(found, key, which=0):
    if len(found.get(key, ())) <= which:
        raise Unresolved(f"Missing surface response {key} number {which}")
    return found[key][which]


def shift_bound(x, y, winding=0):
    z = (abs(winding)*2*pi+64*Q*(abs(x)+abs(y)))/116
    return (T*pi/128)*((x*Q)**4+(y*Q)**4+z**4)


def mobile(found, key):
    return line(found, key).work+SIGNS*shift_bound(*key)


def fit(found):
    """Use only the first three x harmonics. Eliminate the fee before fitting."""
    a, b, c = (mobile(found, key) for key in (X, XX, XXX))
    d, e = b-a[::-1], c-a[::-1]
    u = cos(Q)**2
    r = np.array([8*u*(2*u-1)/(4*u-1), 8/3])
    top, bottom = e**2-r[::-1]*d[::-1]**2, 2*(r*d-e[::-1])
    if min(d[0], e[0]-d[1], bottom[0], top[0]) <= 0:
        raise Unresolved("Three axial readings fail the dispersion test")
    first = top/bottom[::-1]
    kinetic = d*(2*first+d)/np.array([3, 4*u-1])
    squared = first**2-kinetic[::-1]
    if min(squared) <= 0:
        raise Unresolved("Rest price unresolved")
    fee = a-first[::-1]
    return dict(first=first, kinetic=kinetic, rest=np.sqrt(squared), fee=fee)


def magnitude(peak, fee, allowance):
    e = peak.work-fee[::-1]+SIGNS*allowance
    if e[0] <= 0:
        raise Unresolved("No positive branch")
    return e


def parity_fit(found, side):
    """Two signed internal contrasts remove the unknown fee at one address."""
    first, third = line(found, X), line(found, XXX)
    one, three = (np.sort(side*row.arm["parity"]) for row in (first, third))
    if not 0 < three[0] <= three[1] < one[0]:
        raise Unresolved("No ordered positive parity fractions")
    delta = third.work-first.work[::-1]
    error = shift_bound(*XXX)/three[0]+shift_bound(*X)/one[0]
    if delta[0] <= error:
        raise Unresolved("No resolved work difference")
    return (delta+SIGNS*error)/(1/three-1/one[::-1])


def vertical(found):
    higher = [row for row in found.get(ZERO, ()) if row.work[0] > 2]
    if len(higher) != 1:
        raise Unresolved("No isolated higher surface-constant line")
    return higher[0]


def frame(found, scale):
    x = scale["kinetic"]
    fee, mass = scale["fee"], scale["rest"]

    def component(key):
        e = magnitude(line(found, key), fee, shift_bound(*key))
        return e**2-mass[::-1]**2

    y, diag = component(Y), component(XY)
    # Enclose the linearized quadratic form at unit surface harmonics.
    def linear(value, factor):
        return value/np.array([1., 1-(factor*Q)**2/3])

    x, y, diag = linear(x, 1), linear(y, 1), linear(diag, 128/116)
    cross = (diag-(x+y)[::-1])/2
    if cross[0] <= 0 <= cross[1]:
        raise Unresolved("Unresolved sign of shear")
    centre = np.array([[x.mean(), cross.mean()], [cross.mean(), y.mean()]])
    radius = np.linalg.norm([np.ptp(x), np.ptp(y), np.ptp(cross), np.ptp(cross)])/2
    floor = span(np.linalg.eigvalsh(centre)[0], radius)
    if min(floor[0], x[0]-floor[1], y[0]-floor[1]) <= 0:
        raise Unresolved("No resolved surface or normal term")
    surface = np.sqrt(floor)/(T*Q)
    # Two opposite travelling momenta, two spin seats each.
    volume = 1/(8*line(found, X).rate[::-1])
    depth = reader.one(*(volume/SIZE**2), range(116, 137))
    high = vertical(found)
    vertical_price = magnitude(high, fee, shift_bound(0, 0, 1))
    normal2 = vertical_price**2-mass[::-1]**2
    if normal2[0] <= 0:
        raise Unresolved("No normal response")
    normal = np.sqrt(normal2)/(T*sin(2*pi/depth))

    def shift(value):
        extent = depth*np.sqrt(value-floor[::-1])/(T*Q*normal[::-1])
        return reader.one(*extent, range(1, 65))

    shifts = (shift(x), int(np.sign(cross.mean()))*shift(y))
    angles = np.arccos(high.arm["across"][::-1])
    height = reader.one(*(depth*angles/(2*pi)), range(1, (depth+1)//2))
    return dict(volume=volume, period=depth, shift=shifts, separation=height,
                lateral=surface, normal=normal, isotropic=bool(intersects(surface, normal)))
