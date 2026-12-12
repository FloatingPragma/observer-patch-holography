"""Offline headline check of the OpenWave row 30 package on Reciprocal Seam.

Run from the repository root:  python3 -I -B openwave/30/headline.py
Optional: --data DIR reads the five receipts from another folder (for mutation tests).

Python 3.11 or later, standard library only. No repository import, no network, no
archive. The script recomputes the row's headline numbers from the rawest entries the
copied receipts hold, compares them with the values the package states (STATED below),
runs negative controls that must be rejected, and exits nonzero on any mismatch.

Where a number can only be read back from a stored summary, the output says "read back".
The counts in cell-readings.json are seeded draws from an outcome law that the research
code computes; the computed values carry the claim and the draws test the reader.
"""

import argparse
from fractions import Fraction as Fr
from math import asin, atan2, ceil, cos, exp, floor, lgamma, log, pi, sin, sqrt, tau
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent

# Values stated in the package (README.md, PR.md, CELL.md, METHOD_NOTE.md).
STATED = {
    "valley_energy_bounds_1e10": (406046176983, 406046176984),
    "cone_coefficient_s": 0.0028113373,
    "conical_doublets": 7,
    "flat_bands": 10,
    "flat_bands_at_43": 4,
    "inverse_remainder_C": Fr(51, 21807104),
    "refinement_rows": 36,
    "k3_eta2_N384_positive": 0.009645454,
    "k3_eta2_limit": 0.0097388,
    "fit_c_over_sa_range": (0.95592, 1.01399),
    "omega0_over_sa_sqrt3_half": {0: 0.0, 1: 1.00236, 2: 2.00936, 3: 3.02096, 4: 4.03707, 6: 6.08260, -2: 1.99046},
    "largest_heldout_relative_miss": 1.911e-4,
    "held_spectral_frequency_nano": {(1, 0): 45999.9, (1, 2): 80047.8, (4, 2): 157816.4, (1, -2): 122432.9},
    "held_measured_indices": {(1, 0): (257, 128), (1, 2): (257, 130), (4, 2): (260, 130), (1, -2): (257, 126)},
    "slope_nano": (2780320, 2836968),
    "current_counts": (188999, 514, 33364919),
    "tick_exposure_nano": (3137469362, 3143220694),
    "quarter_tick_rate": 0.14634,
    "three_pi_rate": 0.85355,
    "positive_1_2_calibrated_nano": (79925, 80237),
    "packet_means": {"released_lower": -8.97816, "released_upper": 8.98428, "ordinary_quiet": 0.00131},
    "packet_mean_radius": 0.156,
    "displacement_forecast": (8.94, 9.13),
    "port_arrivals": (358054, 524288, 0.681742, 0.006979),
    "second_launch_archived_rebooked": (0, 357687),
    "levels_below_40_57": {"congruent": 0, "all_gateways": 24, "archived": 44},
}

SHOTS, GRID, BANKS = 2**25, 2**32, 320
RADIUS = sqrt(log(2*BANKS/.01)/(2*SHOTS)) + 1/GRID
HAND_TICKS = tuple(2**j for j in range(14))
N = 384
A = tau/N


class Reject(Exception):
    pass


def require(ok, message):
    if not ok:
        raise Reject(message)


def close(x, y, tol):
    return abs(x - y) <= tol


# ---------------------------------------------------------------- polynomials
def peval(c, y):
    v = 0
    for a in c:
        v = v*y + a
    return v


def pderiv(c):
    n = len(c) - 1
    return [a*(n - i) for i, a in enumerate(c[:-1])]


def pmul(p, q):
    out = [0]*(len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a*b
    return out


def prem(p, q):
    p = [Fr(a) for a in p]
    q = [Fr(a) for a in q]
    while len(p) >= len(q) and any(p):
        f = p[0]/q[0]
        for i in range(len(q)):
            p[i] -= f*q[i]
        p = p[1:]
    while p and p[0] == 0:
        p = p[1:]
    return p


def pgcd_degree(p, q):
    while q:
        p, q = q, prem(p, q)
    return len(p) - 1


def sturm_real_roots(p):
    seq = [[Fr(a) for a in p], [Fr(a) for a in pderiv(p)]]
    while True:
        r = prem(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-a for a in r])

    def changes(sign_of):
        signs = [s for s in map(sign_of, seq) if s != 0]
        return sum(1 for a, b in zip(signs, signs[1:]) if a*b < 0)
    at_minus = changes(lambda c: (1 if c[0] > 0 else -1)*(-1)**(len(c) - 1))
    at_plus = changes(lambda c: 1 if c[0] > 0 else -1)
    return at_minus - at_plus


# ---------------------------------------------------------------- spectral map
class Map:
    def __init__(self, spectrum):
        self.P = spectrum["P_descending"]
        self.Q = spectrum["Q_descending"]
        self.L = spectrum["flat_descending"]
        lo, hi = (Fr(x) - 85 for x in spectrum["lowest_twice_energy_interval"])
        require(peval(self.P, lo)*peval(self.P, hi) < 0, "No valley root of P in the stated interval")
        for _ in range(60):
            mid = (lo + hi)/2
            if peval(self.P, lo)*peval(self.P, mid) <= 0:
                hi = mid
            else:
                lo = mid
        self.ystar = float((lo + hi)/2)
        self.estar = (self.ystar + 85)/2
        self.estar_exact = ((lo + 85)/2, (hi + 85)/2)
        self.s = abs(peval(self.Q, self.ystar))/(2*abs(peval(pderiv(self.P), self.ystar)))

    def branch(self, rho, sign):
        """E - E* on the lowest pair: the root of P - sign*rho*Q on 81.19 <= 2E <= 81.23."""
        if rho == 0:
            return 0.0
        g = lambda y: peval(self.P, y) - sign*rho*peval(self.Q, y)
        lo, hi = -3.81, -3.77
        require(g(lo)*g(hi) < 0, "Branch leaves the bounded interval")
        for _ in range(200):
            mid = (lo + hi)/2
            if g(lo)*g(mid) <= 0:
                hi = mid
            else:
                lo = mid
        return ((lo + hi)/2 - self.ystar)/2


def rho_mode(a, k, eta):
    v = 2*pi/3 + a*eta
    u = pi + v/2 + a*k
    return abs(1 + complex(cos(u), -sin(u)) + complex(cos(v), -sin(v)))


def check_spectrum(spectrum, out):
    m = Map(spectrum)
    lo, hi = STATED["valley_energy_bounds_1e10"]
    require(Fr(lo, 10**10) <= m.estar_exact[0] and m.estar_exact[1] <= Fr(hi, 10**10),
            "Valley energy outside its stated bounds")
    require(close(m.s, STATED["cone_coefficient_s"], 5e-11), f"Cone coefficient {m.s}")
    P, Q, L = m.P, m.Q, m.L
    roots = sturm_real_roots(P)
    require(roots == STATED["conical_doublets"] == len(P) - 1, f"P has {roots} real roots")
    require(pgcd_degree(P, pderiv(P)) == 0 and pgcd_degree(P, Q) == 0 and pgcd_degree(P, L) == 0,
            "A valley root is repeated or shared with Q or the flat factor")
    flat = pmul(pmul(pmul(pmul([1, -1], [1, -1]), pmul([1, -1], [1, -1])),
                     [1, -19, 13, 41]), [1, -17, 11, 37])
    require(flat == L and len(L) - 1 == STATED["flat_bands"], "Flat factor differs")
    # (y - 1)^4 times two cubics that do not vanish at y = 1: four flat levels at E = (1 + 85)/2 = 43.
    require(peval([1, -19, 13, 41], 1) != 0 and peval([1, -17, 11, 37], 1) != 0 and
            STATED["flat_bands_at_43"] == 4 and (1 + 85)/2 == 43, "Flat level at E = 43")
    for d in spectrum["valley_doublets"]:
        ya, yb = (Fr(2*b, 10**10) - 85 for b in d["energy_bounds_1e10"])
        require(peval(P, ya)*peval(P, yb) < 0, "Stored doublet bound holds no root")
        y = float((ya + yb)/2)
        s = abs(peval(Q, y))/(2*abs(peval(pderiv(P), y)))
        require(close(s, d["cone_coefficient_approx"], 1e-10), "Doublet slope differs")
    C = Fr(51, 4*176**3)
    require(C == STATED["inverse_remainder_C"] == Fr(spectrum["uniform_quadratic_inverse_remainder"]),
            "Inverse-function remainder differs")
    rows = spectrum["refinement"]
    require(len(rows) == STATED["refinement_rows"], "Refinement table size")
    for r in rows:
        a = tau/r["period"]
        k, eta = r["longitudinal_offset"], r["transverse_offset"]
        rho = rho_mode(a, k, eta)
        got = [m.branch(rho, -1)/a, m.branch(rho, 1)/a]
        for x, y in zip(got, r["scaled_relative_frequencies"]):
            require(close(x, y, 2e-9), f"Refinement {r['period'], eta, k}: {x} against {y}")
        rr = sqrt(k*k + .75*eta*eta)
        B = k*k/2 + eta*eta/4
        ceiling = a*(B/352 + float(C)*(rr + a*B)**2)
        require(close(ceiling, r["absolute_error_ceiling"], 2e-9), "Error ceiling differs")
        require(close(m.s*rr, r["limiting_magnitude"], 2e-9), "Limiting magnitude differs")
        for x in got:
            require(abs(abs(x) - m.s*rr) <= ceiling + 1e-12, "A refinement mode leaves the bound")
        if r["period"] == 384 and k == 3 and eta == 2:
            require(close(got[1], STATED["k3_eta2_N384_positive"], 2e-9), "k=3, eta=2 frequency")
            require(close(m.s*rr, STATED["k3_eta2_limit"], 5e-8), "k=3, eta=2 limit")
    out["valley_energy"] = f"{float(m.estar_exact[0]):.10f}"
    out["cone_coefficient_s"] = round(m.s, 10)
    out["conical_doublets_flat_bands"] = [roots, len(L) - 1]
    out["refinement_rows_inside_bound"] = len(rows)
    return m


def check_winding(m, winding, out):
    require(close(winding["valley_energy"], m.estar, 1e-11) and
            close(winding["cone_coefficient_s"], m.s, 1e-12), "Winding receipt uses another map")
    a = A
    misses, speeds = [], []
    for w in winding["N384_by_winding"]:
        eta = w["eta"]
        ks = [float(Fr(r["k"])) for r in w["rows"]]
        om = [(abs(m.branch(rho_mode(a, k, eta), 1)) + abs(m.branch(rho_mode(a, k, eta), -1)))/2 for k in ks]
        for x, r in zip(om, w["rows"]):
            require(close(x, r["omega_exact"], 1e-15 + 1e-9*x), f"Winding {eta}: omega differs")
        c2 = (om[1]**2 - om[0]**2)/(ks[1]**2 - ks[0]**2)
        w02 = max(0.0, om[0]**2 - c2*ks[0]**2)
        c_ratio = sqrt(c2)/(m.s*a)
        w0_ratio = sqrt(w02)/(m.s*a*sqrt(3)/2)
        require(close(c_ratio, w["fit_c_over_s_a"], 1e-6), f"Fitted speed at eta {eta}")
        require(close(w0_ratio, STATED["omega0_over_sa_sqrt3_half"][eta], 6e-6), f"Fitted gap at eta {eta}")
        speeds.append(c_ratio)
        for k, x in zip(ks[2:], om[2:]):
            misses.append(abs(sqrt(c2*k*k + w02) - x)/x)
    lo, hi = STATED["fit_c_over_sa_range"]
    require(close(min(speeds), lo, 6e-6) and close(max(speeds), hi, 6e-6), "Fitted speed range")
    require(close(max(misses), STATED["largest_heldout_relative_miss"], 5e-8), f"Largest miss {max(misses)}")
    out["fit_speed_over_s_a"] = [round(min(speeds), 5), round(max(speeds), 5)]
    out["gap_over_s_a_sqrt3_half"] = {str(k): v for k, v in STATED["omega0_over_sa_sqrt3_half"].items()}
    out["largest_heldout_relative_miss"] = f"{max(misses):.4e}"


# ---------------------------------------------------------------- binomial limits
def _betacf(a, b, x):
    tiny = 1e-300
    c, d = 1.0, 1.0 - (a + b)*x/(a + 1)
    d = 1/(d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 400000):
        for aa in (m*(b - m)*x/((a - 1 + 2*m)*(a + 2*m)),
                   -(a + m)*(a + b + m)*x/((a + 2*m)*(a + 1 + 2*m))):
            d = 1 + aa*d
            d = 1/(d if abs(d) > tiny else tiny)
            c = 1 + aa/c
            c = c if abs(c) > tiny else tiny
            h *= d*c
        if abs(d*c - 1) < 1e-15:
            return h
    raise Reject("Incomplete beta did not converge")


def betainc(a, b, x):
    if x <= 0 or x >= 1:
        return float(x >= 1)
    front = exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a*log(x) + b*log(1 - x))
    if x < (a + 1)/(a + b + 2):
        return front*_betacf(a, b, x)/a
    return 1 - front*_betacf(b, a, 1 - x)/b


def beta_quantile(q, a, b):
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi)/2
        lo, hi = (mid, hi) if betainc(a, b, mid) < q else (lo, mid)
        if hi - lo < 1e-17:
            break
    return (lo + hi)/2


def clopper_pearson(k):
    tail = .01/(2*BANKS)
    lo = beta_quantile(tail, k, SHOTS - k + 1) if k else 0.0
    hi = beta_quantile(1 - tail, k + 1, SHOTS - k) if k < SHOTS else 1.0
    return max(0.0, lo - 1/GRID), min(1.0, hi + 1/GRID)


def nano(pair):
    return [floor(pair[0]*1e9), ceil(pair[1]*1e9)]


# ---------------------------------------------------------------- cell readings
def phase_interval(readings, failed):
    eta = failed/SHOTS + RADIUS
    radius = asin(2*eta + 2*sqrt(2)*RADIUS)
    lo, hi = -1.0, 1.0
    for ticks, (x, y) in zip(HAND_TICKS, readings, strict=True):
        t = pi*ticks
        a = atan2(2*y/SHOTS - 1, 2*x/SHOTS - 1)
        windings = range(ceil((t*lo - a - radius)/tau), floor((t*hi - a + radius)/tau) + 1)
        require(len(windings) == 1, "Ambiguous signed frequency at a clock reading")
        angle = a + tau*windings[0]
        lo, hi = max(lo, (angle - radius)/t), min(hi, (angle + radius)/t)
    return lo, hi


def check_clock(readings, out):
    dimer = readings["reference_dimer"]
    controls = dict((t, c) for t, c in dimer["calibration_ticks_and_right_clicks"])
    p = clopper_pearson(controls[0.25])
    T = [8*asin(sqrt(x)) for x in p]
    got = nano(T)
    require(all(abs(g - s) <= 1 for g, s in zip(got, STATED["tick_exposure_nano"])) and
            got == dimer["quarter_clock_exposure_per_tick_nano"], f"Tick exposure {got}")
    require(T[0] < pi < T[1], "Measured tick exposure excludes pi")
    rate = controls[0.25]/SHOTS
    require(close(rate, STATED["quarter_tick_rate"], 5e-6), "Quarter-tick rate")
    for ticks, clicks in controls.items():
        require(abs(clicks/SHOTS - sin(pi*ticks/2)**2) <= 2*RADIUS, f"Dimer control at {ticks} ticks")
    out["tick_exposure_nano"] = got
    out["quarter_tick_rate"] = round(rate, 5)
    return [int(x) for x in got]


def reject_three_pi(readings):
    """Negative control: a commissioned clock of 3*pi exposure per tick."""
    clicks = dict((t, c) for t, c in readings["reference_dimer"]["calibration_ticks_and_right_clicks"])
    predicted = sin(3*pi*0.25/2)**2
    require(close(predicted, STATED["three_pi_rate"], 5e-6), "3-pi prediction")
    observed = clicks[0.25]/SHOTS
    require(abs(observed - predicted) <= 2*RADIUS,
            f"3-pi clock predicts quarter-tick rate {predicted:.5f}, measured {observed:.5f}")


def check_cell(readings, m, out):
    require(readings["shots_per_bank"] == SHOTS and readings["uniform_draw_bins"] == GRID and
            readings["period"] == N and readings["K_indices"] == [256, 128], "Bank settings differ")
    require(readings["confidence_marginals"] <= BANKS, "Marginals exceed the Bonferroni budget")
    current = readings["K_current_positive_negative_zero"]
    require(tuple(current) == STATED["current_counts"] and sum(current) == SHOTS, "Current bank")
    a, b = clopper_pearson(current[0]), clopper_pearson(current[1])
    slope = [(a[0] - b[1])/2, (a[1] - b[0])/2]
    require(nano(slope) == list(STATED["slope_nano"]) == readings["calibrated_cone_slope_nano"],
            f"Slope interval {nano(slope)}")
    require(slope[0] <= m.s <= slope[1], "Spectral slope outside the current calibration")
    tick = check_clock(readings, out)
    same = [2*x/SHOTS - 1 for x in readings["same_K_arms_longest_XY_bright"]]
    quarter = [2*x/SHOTS - 1 for x in readings["quarter_turn_reference_XY_bright"]]
    require(close(same[0], 1, 2*RADIUS) and close(same[1], 0, 2*RADIUS) and
            close(quarter[0], 0, 2*RADIUS) and close(quarter[1], 1, 2*RADIUS), "Sign convention of the time reader")
    C = 51/(4*176**3)
    held = {}
    for h in readings["held"]:
        idx = []
        for x, y in h["translation_XY_bright"]:
            mx, my = 2*x/SHOTS - 1, 2*y/SHOTS - 1
            ok = [j for j in range(N) if abs(cos(tau*j/N) - mx) <= 2*RADIUS and abs(sin(tau*j/N) - my) <= 2*RADIUS]
            require(len(ok) == 1, "Translation reading identifies no unique index")
            idx.append(ok[0])
        require(idx == h["measured_indices"], "Translation indices differ")
        hj = (idx[0] - 256, idx[1] - 128)
        require(STATED["held_measured_indices"][hj] == tuple(idx), "Held setting differs")
        u, v = tau*idx[0]/N, tau*idx[1]/N
        rho = abs(1 + complex(cos(u), -sin(u)) + complex(cos(v), -sin(v)))
        forecast = nano((max(0.0, slope[0]*rho - C*rho*rho), slope[1]*rho + C*rho*rho))
        require(all(abs(g - s) <= 1 for g, s in zip(forecast, h["finite_magnitude_prediction_nano"])),
                f"Forecast {hj}: {forecast}")
        eta, k = hj[1], hj[0] - hj[1]/2
        omega = (m.branch(rho_mode(A, k, eta), 1) - m.branch(rho_mode(A, k, eta), -1))/2*1e9
        require(close(round(omega, 1), STATED["held_spectral_frequency_nano"][hj], 0.051), f"Spectral line {hj}: {omega}")
        f_lo, f_hi = h["finite_magnitude_prediction_nano"]
        require(f_lo <= omega <= f_hi, "Spectral line outside its forecast")
        for row in h["signed_clock"]:
            sign = row["branch"]
            interval = phase_interval(row["XY_bright_by_dimer_tick"], row["coarse_window_failures"])
            got = nano(interval)
            require(got == row["signed_frequency_nano"], f"Signed clock {hj}/{sign}: {got}")
            require(got[0]*got[1] > 0 and (got[0] > 0) == (sign > 0), "Clock does not resolve the sign")
            require(got[0] <= sign*omega <= got[1], "Spectral line outside the signed clock interval")
            mag = sorted(abs(x) for x in got)
            require(max(mag[0], f_lo) <= min(mag[1], f_hi), "Clock and forecast disagree")
            cal = [pi*f/t for f in got for t in tick]
            cal = nano((min(cal), max(cal)))
            require(cal == row["measured_clock_signed_frequency_nano"], "Clock calibration differs")
            if hj == (1, 2) and sign == 1:
                require(tuple(cal) == STATED["positive_1_2_calibrated_nano"], f"Positive (1,2) line {cal}")
                out["positive_1_2_per_exposure_nano"] = cal
        held[f"{hj[0]},{hj[1]}"] = round(omega, 1)
    out["slope_interval_nano"] = nano(slope)
    out["held_spectral_frequency_nano"] = held


def packet_stats(row):
    counts = row["column_counts_through_last_nonempty"]
    first = row["first_nonempty_column"]
    cols = range(first, first + len(counts))
    total = sum(counts)
    mean = sum(c*n for c, n in zip(cols, counts))/total
    regions = [sum(n for c, n in zip(cols, counts) if c < -3),
               sum(n for c, n in zip(cols, counts) if -3 <= c <= 3),
               sum(n for c, n in zip(cols, counts) if c > 3)]
    return total, mean, regions


def check_packet(readings, m, out):
    radius = 383*RADIUS
    require(radius <= STATED["packet_mean_radius"], "Mean radius")
    lo, hi = (x*pi*1024 for x in (2780320e-9, 2836968e-9))
    require(round(lo, 2) == STATED["displacement_forecast"][0] and round(hi, 2) == STATED["displacement_forecast"][1],
            "Displacement forecast")
    sp = readings["strip_packet"]
    require(sp["transverse_index"] == 128 and sp["exposure_in_dimer_ticks"] == 1024, "Packet settings")
    stats = {row["setting"]: (row, *packet_stats(row)) for row in sp["terminal"]}
    means = {k: v[2] for k, v in stats.items()}
    # Physical gates first: ordinary service leaves the stock in place, released packets travel.
    require(abs(means["ordinary_quiet"]) <= radius,
            f"ordinary quiet service mean column {means['ordinary_quiet']:+.5f} exceeds the radius {radius:.3f}")
    require(means["released_lower"] < -lo + radius and means["released_upper"] > lo - radius,
            "Released packets do not travel")
    for name, (row, total, mean, regions) in stats.items():
        require(total == SHOTS and regions == row["left_center_right_counts"], f"{name} counts")
        require(round(mean, 5) == row["observed_mean_column"] == STATED["packet_means"][name], f"{name} mean {mean}")
        require(abs(mean - row["expected_mean_column"]) <= radius, f"{name} draw off its computed mean")
    out["packet_mean_columns"] = {k: round(v, 5) for k, v in means.items()}
    out["packet_computed_mean_columns"] = {k: v[0]["expected_mean_column"] for k, v in stats.items()}
    out["packet_mean_radius"] = round(radius, 4)


# ---------------------------------------------------------------- settled matter
def check_flux(flux, out):
    """Exact comparison: a contrast is real + i*sqrt(3)*coefficient with rational entries."""
    exact = lambda f: (Fr(f["real"]), Fr(f["imaginary_coefficient_of_sqrt3"]))
    readers = flux["readers"]
    base = {f["m"]: exact(f) for f in readers["upper_neutral"][0]["translation_fringes"]}
    # Spatial settings m = 0, 1, 2: contrast exp(i*pi*m/3) = (1, 0), (1/2, sqrt(3)/2), (-1/2, sqrt(3)/2).
    require(base == {0: (1, 0), 1: (Fr(1, 2), Fr(1, 2)), 2: (Fr(-1, 2), Fr(1, 2))}, "Spatial phase settings")
    waits = []
    for r in readers["upper_neutral"]:
        require(r["matched_translation_arms"] == 6 and r["changing_field_words"] == 0, "Neutral arms")
        for f in r["translation_fringes"]:
            require(exact(f) == base[f["m"]], f"Neutral mode {f['m']} advanced after {r['waits']} waits")
        waits.append(r["waits"])
    for r in readers["lower_charged"]:
        restored = r["waits"] == 0 or r["undo_field_before_read"]
        cs = [exact(f) for f in r["translation_fringes"]]
        require((r["matched_translation_arms"] == 6) == restored, "Charged arms")
        require(cs == [base[i] for i in range(3)] if restored else all(c == (0, 0) for c in cs), "Charged fringe")
    require(flux["neutral_relative_eigenphase_per_wait_for_modes_0_1_2"] == ["0", "0", "0"], "Stored eigenphases")
    out["neutral_temporal_advance_modes_0_1_2"] = [0, 0, 0]
    out["neutral_waits_compared"] = sorted(set(waits))
    out["charged_contrast_after_1_or_4_waits"] = 0


def check_ports(ports, out):
    recs = {r["wiring"]: r for r in ports["records"]}
    first = recs["archived_enrollment"]["held_loads"][0]
    arrived, issued = first["arrived"], first["issued"]
    f, err, rad = first["scalar_forecast_probability"], first["forecast_error_upper"], first["simultaneous_99_sampling_radius"]
    require((arrived, issued, f) == STATED["port_arrivals"][:3] and err < STATED["port_arrivals"][3],
            "Port arrival record")
    require(abs(arrived/issued - f) <= err + rad, "Forecast misses the held arrival")
    second = (recs["archived_enrollment"]["held_loads"][1]["arrived"],
              recs["rebook_all_geometric_gateways"]["held_loads"][1]["arrived"])
    require(second == STATED["second_launch_archived_rebooked"], "Second launch")
    below = lambda rows: dict(rows)[40.57]
    levels = {"congruent": below(ports["rebooked_congruent_mouth_control_counts"]),
              "all_gateways": below(recs["rebook_all_geometric_gateways"]["states_below_exchange_energy"]),
              "archived": below(recs["archived_enrollment"]["states_below_exchange_energy"])}
    require(levels == STATED["levels_below_40_57"], "Level counts")
    out["port_arrival_fraction_and_forecast (read back)"] = [round(arrived/issued, 6), f]
    out["second_launch_archived_vs_rebooked (read back)"] = list(second)
    out["levels_below_40_57 (read back)"] = levels


# ---------------------------------------------------------------- negative controls
def negative_controls(data, m):
    results = []

    def expect_reject(name, fn):
        try:
            fn()
        except Reject as e:
            results.append(f"{name}: rejected ({e})")
            return
        raise SystemExit(f"FAIL: negative control '{name}' was accepted")

    expect_reject("clock of 3*pi exposure per tick", lambda: reject_three_pi(data["readings"]))

    def planted_shift():
        r = json.loads(json.dumps(data["readings"]))
        r["strip_packet"]["terminal"][2]["first_nonempty_column"] += 9
        check_packet(r, m, {})
    expect_reject("ordinary service with a planted 9-column drift", planted_shift)

    def changed_map():
        s = json.loads(json.dumps(data["spectrum"]))
        s["P_descending"][-1] += 1
        check_spectrum(s, {})
    expect_reject("valley polynomial with one coefficient changed", changed_map)

    def advanced_neutral():
        f = json.loads(json.dumps(data["flux"]))
        f["readers"]["upper_neutral"][1]["translation_fringes"][1].update(real="-1/2", imaginary_coefficient_of_sqrt3="1/2")
        check_flux(f, {})
    expect_reject("neutral mode m=1 given a temporal advance", advanced_neutral)

    def swapped_clock():
        r = json.loads(json.dumps(data["readings"]))
        h = r["held"][1]["signed_clock"]
        h[1]["XY_bright_by_dimer_tick"] = h[0]["XY_bright_by_dimer_tick"]
        check_cell(r, m, {})
    expect_reject("upper-branch clock record replaced by the lower branch", swapped_clock)
    return results


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--data", type=Path, default=HERE/"data")
    args = cli.parse_args()
    load = lambda name: json.loads((args.data/name).read_text())
    data = {"spectrum": load("cell-spectrum.json"), "readings": load("cell-readings.json"),
            "winding": load("row30-winding.json"), "flux": load("flux-release.json"),
            "ports": load("port-graph.json")}
    out = {}
    try:
        m = check_spectrum(data["spectrum"], out)
        check_winding(m, data["winding"], out)
        check_cell(data["readings"], m, out)
        check_packet(data["readings"], m, out)
        check_flux(data["flux"], out)
        check_ports(data["ports"], out)
    except Reject as e:
        print(f"FAIL: {e}")
        return 1
    controls = negative_controls(data, m)
    print(json.dumps(out, indent=1))
    for line in controls:
        print("negative control", line)
    print("OW-30 headline reproduced: spectral map, held clocks, packets, settled-matter fringes, port record.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
