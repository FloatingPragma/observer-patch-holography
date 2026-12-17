"""Register three private modular marks by reciprocal electric responses on X."""

import json
from cmath import phase
from fractions import Fraction as F
from itertools import combinations, pairwise
from math import asin, atanh, exp, pi, sqrt, tan

import numpy as np

from . import joint_plan as jp
from .contrast_bounds import ZERO, Bounds, ball
from .registration import HERE, digest

INPUT = HERE / "clock_triangle_signs.json"
SCORE = HERE / "joint_score.json"
FRAME = HERE / "joint_frame.json"
ANGLE = jp.ANGLE
ERROR = jp.EPS
STOCK = jp.TALLY
UNIT = asin(2 * sqrt(2) * ERROR / 0.80) / ANGLE
FIELD_ERROR = 2 * UNIT
CLOCK_TOL = 1e-12
INTEGRATION_ERROR = 2.11e-9  # joint_audit.bound(), caps checked on TX too


def radius(x):
    return float(max(abs(x.lo), abs(x.hi)))


def centre(x):
    return float((x.lo + x.hi) / 2)


def cover(x, e=0.0):
    return ball(F(str(float(x))), F(str(float(e + CLOCK_TOL))))


def multiple(k):
    return Bounds(F(k), F(k))


def interval(endpoints):
    lo, hi = endpoints
    return Bounds(F(str(lo)), F(str(hi)))


def difference(later, earlier):
    if later is earlier:
        return ZERO
    l, e = jp.cross(later), jp.cross(earlier)
    x = -phase(l / e)
    assert abs(x) < 2.9 and min(abs(l), abs(e)) > 0.249
    return cover(x, jp.budget(l) + jp.budget(e))


def calibrations(raw):
    result = {}
    for h, v in raw["standards"].items():
        z = jp.units(v)
        pol = z["rest_polarization"]
        a = interval([2 * atanh(pol - 2 * ERROR), 2 * atanh(pol + 2 * ERROR)])
        zero, one = v["passive"]
        result[h] = {
            "step": difference(one, zero),
            "log_ratio": a,
            "origin": zero,
            "idle": interval(z["idle"]),
            "active": interval(z["active"]),
            "g": interval(z["g_band"]),
        }
    return result


def transfer(row):
    return jp.detector(row["send"]) - jp.detector(row["quiet"])


def hear(standard, rows):
    def local(x):
        return centre(difference(x, standard["origin"]))

    data = []
    for entry in rows:
        ordered = sorted(entry["records"], key=lambda v: local(v["mark"]))
        # The blind window includes the first response. Check that there
        # are no missing local reads in the reported window.
        for x, y in pairwise(ordered):
            gap = difference(y["mark"], x["mark"]) / standard["step"]
            if gap.lo > 1 or gap.hi < 1:
                raise ValueError("gap in receiver marks")
        samples = [(r["mark"], transfer(r)) for r in ordered]
        first = next(
            (i for i, (_, x) in enumerate(samples) if abs(x) > FIELD_ERROR), None
        )
        if first is None:
            raise ValueError("unresolved field onset")
        assert all(abs(x) <= FIELD_ERROR for _, x in samples[:first])
        if samples[first][1] < 0.1:
            raise ValueError("opposite or uncalibrated pulse")
        data.append((entry["source"], samples[first:]))
    return data


def scans(raw, standards):
    ans = {}
    for (a, b), rows in raw["links"].items():
        heard = hear(standards[b], rows)
        ans[a + b] = sorted(
            heard, key=lambda t: centre(difference(t[0], standards[a]["origin"]))
        )
    return ans


class Registration:
    """Two forward responses and one return per branch fix the affine map."""

    def __init__(self, meters, data):
        self.meters = meters
        self.zero = data["PW"][0][0]
        self.branches = {}
        for h in "WT":
            first, _, last = data["P" + h]
            # The centres of the two local systems are different events.
            x0, y0 = first[0], first[1][0][0]
            r = difference(last[1][0][0], y0) / difference(last[0], x0)
            back = data[h + "P"][0]
            x = difference(back[1][0][0], x0)
            y = difference(back[0], y0)
            delay = (r * x - y) / multiple(2)
            if delay.lo <= 0:
                raise ValueError("invalid two-way delay")
            self.branches[h] = (x0, y0, r, delay)

    def ptime(self, h, reading):
        if h == "P":
            value = difference(reading, self.zero)
        else:
            x0, y0, r, delay = self.branches[h]
            value = difference(x0, self.zero) + (difference(reading, y0) + delay) / r
        return value / self.meters["P"]["step"]

    def report(self):
        p = self.meters["P"]
        out = {}
        for h, (x0, y0, r, d) in self.branches.items():
            v = self.meters[h]
            b = difference(y0, v["origin"]) - d - r * difference(x0, p["origin"])
            idle = r * p["log_ratio"] / v["log_ratio"]
            out[h] = {
                "phase_slope": r.report(),
                "phase_offset": b.report(),
                "delay_in_p_ticks": (d / r / p["step"]).report(),
                "delay_in_local_ticks": (d / v["step"]).report(),
                "passive_modular_per_p_modular": idle.report(),
                "passive_offset": (b / v["log_ratio"]).report(),
                "active_modular_per_p_modular": (
                    r * p["log_ratio"] * v["active"] / v["step"]
                ).report(),
            }
        return out


def closure(data, reg):
    out = {}
    for (a, b), row in data.items():
        residual = []
        for s, times in row:
            x = reg.ptime(a, s)
            for i, (z, _) in enumerate(times, 1):
                diff = reg.ptime(b, z) - x - multiple(i)
                residual.append(diff)
        out[a + b] = {
            "samples": len(residual),
            "max_estimate": max(abs(centre(x)) for x in residual),
            "max_tick_error": max(map(radius, residual)),
            "all_frequencies_phase_bound": pi * max(map(radius, residual)),
            "max_onset_discrepancy": max(abs(e[0][1] - 1 / 9) for _, e in row),
        }
    return out


def loops(data, meters, frame):
    # Use only the slopes from repeated forward launches. At each
    # vertex the incoming and outgoing transmissions are separate trials.
    # Differences of local marks remove every private offset.
    unit = {"P": meters["P"]["step"]}
    for h in "WT":
        (x, a), _, (y, b) = data["P" + h]
        unit[h] = unit["P"] * difference(b[0][0], a[0][0]) / difference(y, x)

    def total(seq, late=False):
        marks = ZERO
        for u, h, v in zip(seq[-1:] + seq[:-1], seq, seq[1:] + seq[:1], strict=True):
            source = data[h + v][1][0]
            receive = data[u + h][1][1][int(late and u + h == "WT")][0]
            marks = marks + difference(receive, source) / unit[h]
        return marks

    table = {}
    for key in ("PW", "PT", "WT"):
        dt = total(key) / multiple(2)
        arm = {}
        for h, view in frame["homes"].items():
            a, b = (view["coordinates"][x] for x in key)
            length = sum(
                (
                    (interval(i) - interval(j)).square()
                    for i, j in zip(a, b, strict=True)
                ),
                ZERO,
            ).root()
            arm[h] = {
                "range": length.report(),
                "range_per_first_delay": (length / dt).report(),
            }
        table[key] = {"half_round_trip": dt.report(), "homes": arm}
    left = total("PWT")
    right = total("PTW")
    return {
        "PWT": left.report(),
        "PTW": right.report(),
        "circulation": (left - right).report(),
        "receive_WT_one_later": (total("PWT", True) - right).report(),
        "arms": table,
    }


def packet(reg, key, record):
    # No common timestamp in the fit. Read a three-stop signed packet
    # in P's calibrated units, one count at a time in the receiver order.
    x, times = record
    a, b = key
    assert len(times) >= 3
    lower = 0.0
    error = 0.0
    values = []
    for j, (z, u) in enumerate(times[:3], 1):
        t = reg.ptime(b, z) - reg.ptime(a, x)
        w = 4.0 ** (1 - j)
        lower += abs(u) - FIELD_ERROR if j == 1 else -w * (abs(u) + FIELD_ERROR)
        error += w * (
            FIELD_ERROR + (abs(u) + FIELD_ERROR) * pi * radius(t - multiple(j))
        )
        values.append([u, centre(t)])
    assert 0 < error < lower

    def at(omega):
        return sum(
            4.0 ** (-i) * u * np.exp(-1j * omega * t) for i, (u, t) in enumerate(values)
        )

    return values, asin(error / lower), lower, at


def reciprocity(reg, data):
    out = {}
    for a, b in combinations("PWT", 2):
        k = a + b
        left, dl, ml, f = packet(reg, k, data[k][0])
        right, dr, mr, g = packet(reg, k[::-1], data[k[::-1]][0])
        out[k] = {
            "forward": left,
            "reverse": right,
            "phase_residual_at_three": phase(f(3) / g(3)),
            "band_error": dl + dr,
            "minimum": min(ml, mr),
            "reciprocity_error": max(
                abs(x[0] - y[0]) for x, y in zip(left, right, strict=True)
            ),
        }
    # Control on actual T marks. Give each of the first three responses
    # the mark written one later, leaving the transmitted signal fixed.
    s, times = data["WT"][0]
    late = sum(
        4.0 ** (-i)
        * x
        * np.exp(-3j * centre(reg.ptime("T", times[i + 1][0]) - reg.ptime("W", s)))
        for i, (_, x) in enumerate(times[:3])
    )
    _, _, _, reverse = packet(reg, "TW", data["TW"][0])
    out["WT"]["one_later_phase"] = phase(late / reverse(3))
    return out


def forecast(cal, meter, order, tag):
    # One source at T. Use its *outgoing* pulses in reverse order of
    # travel. The amplitudes below refer to T's own outward seam TX.
    tape = cal["outgoing"]
    wave = {
        q: [jp.detector(b) - jp.detector(a) for a, b in frames]
        for q, frames in tape.items()
    }
    g = meter["g"]

    def stay(x):
        return 0.5 - tan(x) / (2 * x)

    w = stay(centre(g))
    dw = max(abs(stay(float(x)) - w) for x in (g.lo, g.hi))
    _, events = jp.infer(order, *tag)
    t = jp.detector(cal["held"][tag[0]])
    budget = UNIT
    for j, m, cross in events:
        signs = 1 if m in wave else -1
        measured = wave[m if signs == 1 else m[::-1]]
        impulse = measured[5 - j]
        t += signs * impulse * (0.5 if cross else w)
        if cross:
            t += signs * sum(measured[: 5 - j]) + int(m == "XT") - int(m == "TX")
            budget += FIELD_ERROR * (0.5 + 5 - j)
        else:
            budget += FIELD_ERROR * (abs(w) + dw) + abs(impulse) * dw
    return t, budget


def electric(counts):
    data = np.asarray(counts) / STOCK
    assert data.shape == (2, 3) and np.all(data.sum(axis=1) == 1)
    z = complex(*(data[:, 1] - data[:, 2]))
    return {
        "reading": phase(z) / ANGLE,
        "radius": asin((2 * sqrt(2) * ERROR + INTEGRATION_ERROR) / abs(z)) / ANGLE,
        "frequency": 1 - data[1, 0],
    }


def crossing_choices(raw, measured):
    return [
        i
        for i, k in enumerate(raw["standards"]["W"]["active"], 1)
        if abs(measured - k) / STOCK <= 2 * ERROR
    ]


def held(raw, reg, prior):
    frame, names = [json.loads(p.read_bytes()) for p in [jp.PRIOR, jp.NAMES]]
    table = {
        jp.key(x): x
        for x in jp.order(frame["receivers"]["A"], names["opened"]["A"]["names"])
    }
    selected = prior["homes"]["P"]["check"]["picked"]
    assert selected == prior["homes"]["W"]["check"]["picked"]
    out = {}
    for tag, trial in raw["held_out"].items():
        marker = [
            {h: reg.ptime(h, r) for h, r in trial[t].items()} for t in ("start", "end")
        ]
        duration = {h: marker[1][h] - marker[0]["P"] for h in "PWT"}
        choices = [
            n for n in range(1, 9) if all(v.lo <= n <= v.hi for v in duration.values())
        ]
        if choices != [5]:
            raise ValueError("duration outside the five-write field test")
        modular = {
            h: difference(trial["end"][h], trial["start"][h])
            / reg.meters[h]["log_ratio"]
            for h in "PWT"
        }
        dmax = max(radius(t[h] - t["P"]) for t in marker for h in "WT")
        estimates = {h: electric(y) for h, y in trial["terminal"].items()}
        pred = {
            k: forecast(raw["calibration"], reg.meters["T"], x, tag)
            for k, x in table.items()
        }
        ref, err = pred[selected]
        t = estimates["T"]
        w = abs(t["reading"] - ref) + err + t["radius"]
        out[tag] = {
            "P_start_to_end": {h: v.report() for h, v in duration.items()},
            "local_modular_elapsed": {h: v.report() for h, v in modular.items()},
            "compatible_durations": choices,
            "W_active_compatible": crossing_choices(raw, trial["w_active"]),
            "max_coincidence_error": dmax,
            "phase_cost": pi * dmax,
            "terminal": estimates,
            "orders": {k: x[0] for k, x in pred.items()},
            "predicted": ref,
            "calibration_error": err,
            "residual_with_errors": w,
            "P_W_max_old_gap": max(
                abs(
                    estimates[h]["reading"]
                    - prior["homes"][h]["check"]["read"][tag]["phase"]
                )
                for h in "PW"
            ),
        }
    return out


def audit(raw, registration):
    # No hidden origin enters a fit or a field prediction.
    bias = raw["open_after"]
    p, q = bias["P"]
    truth = {
        k: (z - q) / 108 - (w - p) * pi / 6 for k, (w, z) in bias.items() if k != "P"
    }
    for k, v in truth.items():
        lo, hi = registration.report()[k]["phase_offset"]
        assert lo <= v <= hi

    def settings(bank):
        if isinstance(bank, dict):
            return sum(map(settings, bank.values()))
        if isinstance(bank, list):
            return sum(map(settings, bank))
        return 1

    count = sum(
        settings(raw[k]) for k in ("standards", "links", "calibration", "held_out")
    )
    return {
        "opened_phase_offsets": truth,
        "count_upper": count,
        "sampling_bound": 2 * count * exp(-2 * STOCK * (ERROR - 1e-12) ** 2),
    }


def make():
    raw = json.loads(INPUT.read_bytes())
    prior = json.loads(SCORE.read_bytes())
    frame = json.loads(FRAME.read_bytes())
    assert (
        raw["manifest_sha256"] == prior["manifest_sha256"] == frame["manifest_sha256"]
    )
    assert digest(SCORE) == frame["input"]
    assert digest(HERE / "phase_chart.json") == raw["support"]
    assert raw["trials"] == STOCK and raw["angle"] == ANGLE
    cal = calibrations(raw)
    data = scans(raw, cal)
    registration = Registration(cal, data)
    return {
        **{
            k: raw[k]
            for k in (
                "manifest_sha256",
                "run",
                "seed",
                "release",
                "support",
                "trials",
                "home_ports",
            )
        },
        "inputs": {
            p.name: digest(p) for p in [INPUT, SCORE, FRAME, jp.PRIOR, jp.NAMES]
        },
        "per_entry": ERROR,
        "terminal_characteristic_integration_error": INTEGRATION_ERROR,
        "calibration": {
            h: {k: v.report() for k, v in d.items() if k != "origin"}
            for h, d in cal.items()
        },
        "relative": registration.report(),
        "offset_free": loops(data, cal, frame),
        "onsets_and_repeats": closure(data, registration),
        "packets": reciprocity(registration, data),
        "passages": held(raw, registration, prior),
        "audit": audit(raw, registration),
        "scope": "P,W,T Ramsey phases and paired electric rotations after frozen transfers. Pulse and terminal settings supplied, common reciprocal split response tested. Phase bounds cover clock error per sampled temporal mode only. Neither a speed nor a geometric wave number follows.",
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))
