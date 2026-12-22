"""Independent reduction of raw integer outcome banks. Run directly with Python 3."""
import json
import math
from pathlib import Path

FAMILY = 65536
ALPHA = 0.01
SOURCE_SHOTS = 2**34
PAIRED_SHOTS = 2**44
HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def width(n):
    # A signed event has range two. Include the acquisition's integer-weight rounding.
    return math.sqrt(2 * math.log(2 * FAMILY / ALPHA) / n) + 2e-10


def tally(bank, expected, size=None):
    require(all(type(x) is int and x >= 0 for x in bank) and sum(bank) == expected,
            "an original-start disposition is missing")
    require(size is None or len(bank) == size, "unexpected instrument size")
    return bank


def angle(bank, shots, sense=-1):
    vals = []
    for key in ("X", "Y"):
        hist = tally(bank[key], shots)
        vals.append((hist[0] - hist[1]) / shots)
    z = complex(vals[0], sense * vals[1])
    slack = math.sqrt(2) * width(shots)
    require(abs(z) > slack, "quadratures do not resolve this angle")
    return math.atan2(z.imag, z.real), math.asin(slack / abs(z))


def interval(a):
    x, dx = a
    return [x - dx, x + dx]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def quotient(a, b):
    require(b[0] > 0, "unresolved clock interval")
    ends = [x/y for x in a for y in b]
    return [min(ends), max(ends)]


def unwrap(hand, slots):
    single = interval(angle(hand["1"], PAIRED_SHOTS))
    def total(t):
        lo, hi = interval(angle(hand[str(t)], PAIRED_SHOTS))
        a = math.ceil((t*single[0] - hi) / math.tau)
        b = math.floor((t*single[1] - lo) / math.tau)
        require(a == b, "common hand has ambiguous winding")
        return [lo + a*math.tau, hi + a*math.tau]
    active, padded = total(slots), total(2*slots)
    require(overlap(active, [x/2 for x in padded]), "pacing control disagrees")
    return active, padded


def source_check(source, b):
    counts = {}
    for name, collector in (("upper", 2), ("lower", 0), ("cold", 2), ("separate", 2)):
        hist = tally(source[name], SOURCE_SHOTS, 32)
        count = sum(hist[s*16 + 4 + collector] for s in (0, 1))
        expected = 0.5 if name in ("upper", "lower") else 0
        require(abs(count/SOURCE_SHOTS - expected) < width(SOURCE_SHOTS), "failed coincidence")
        require(not any(h for j,h in enumerate(hist) if j%4 == 3 or (j//4)%4 == 3),
                f"relative sector charge changed in triplet {b}")
        counts[name] = count
    return counts


def speeds(pulses, n):
    intervals = []
    for rail, bank in enumerate(pulses):
        hist = tally(bank, PAIRED_SHOTS, n+5)
        qualified = sum(hist[:n])
        require(qualified and qualified == hist[(1-2*rail) % n], "pulse direction failed")
        err = n * -math.expm1(math.log(ALPHA/FAMILY) / qualified)
        intervals.append([1-err, 1+err])
    return [max(a[0] for a in intervals), min(a[1] for a in intervals)]


def reduce_sector(banks, spatial, speed, n):
    upper, lower = [tally(banks["joint_winding_positive_negative_then_nonemission"][key], SOURCE_SHOTS, 2*n+1)
                    for key in ("upper", "lower")]
    require(upper[1] == 0 and upper[0] > 0 and lower[0] == 0 and lower[1] > 0,
            "opposite zero-winding source control failed")
    births = sum(upper[:-1])
    require(abs(births/SOURCE_SHOTS-0.5) <= width(SOURCE_SHOTS), "missing source normalization")
    negative = sum(upper[1:-1:2])
    require(abs(negative/births - 0.5) < width(births), "half-zone signed pairing failed")
    outer_plus = inner_plus = boundary_plus = 0
    m2 = {}
    rest = None
    for i, axes in enumerate(banks["calibrated_temporal"]):
        require(len(axes) == 2 and all(len(stops) == 2 for stops in axes),
                "a temporal plate or calibration stop is missing")
        wave_number, dw = angle(spatial[i], PAIRED_SHOTS, 1)
        p = [max(0, abs(wave_number)-dw)*speed[0], min(math.pi, abs(wave_number)+dw)*speed[1]]
        for name, stops in enumerate(axes):
            first = angle(stops[0], SOURCE_SHOTS)
            second = angle(stops[1], SOURCE_SHOTS)
            require(abs(math.remainder(second[0]-2*first[0], math.tau)) <= second[1] + 2*first[1],
                    "two-stop independent phase calibration failed")
            e = interval(first)
            require((name == 0 and e[0] > 0) or (name == 1 and e[1] < 0),
                    "temporal label has the opposite calibrated frequency")
            if name:
                continue
            if i == 0:
                rest = e
            distance = min(i, n-i)
            if 4*distance < n:
                require(e[0] > p[1], "a required inner bin has an unresolved future cone")
                inner_plus += upper[2*i]
            elif 4*distance == n:
                require(overlap(e, p), "the light-line bin is inconsistent")
                boundary_plus += upper[2*i]
            else:
                require(e[1] < p[0], "outer bin fails spacelike prediction")
                outer_plus += upper[2*i]
            if i in (0, n//4, 3*n//8):
                m2[str(i)] = [e[0]**2-p[1]**2, e[1]**2-p[0]**2]
    require(rest and outer_plus > 0 and inner_plus+boundary_plus+outer_plus+negative == births,
            "incomplete emission census")
    parked = interval(angle(banks["parked_quarter_positive"], SOURCE_SHOTS))
    require(not overlap(parked, [math.pi/2-width(SOURCE_SHOTS), math.pi/2+width(SOURCE_SHOTS)]),
            "parked and transported quarter-wave are indistinguishable")
    return {"births": births, "negative": negative,
            "negative_fraction_99": interval((negative/births, width(births))),
            "future_inner_positive": inner_plus, "boundary_positive": boundary_plus,
            "spacelike_outer_positive": outer_plus, "rest": rest, "positive_shell_m2": m2,
            "quarter_parked": parked}


def reduce_lab(lab):
    clocks = [interval(angle(bank, PAIRED_SHOTS)) for bank in lab["source_clock"]]
    sources = [source_check(lab["source"][str(b)], b) for b in (0, 1)]
    result = []
    for board in lab["boards"]:
        n, slots = len(board["owners"]), board["slots"]
        require(n in (8,16,32) and n == len(board["spatial"])
                and slots == 5+20*board["primitive_exchanges"], "calendar mismatch")
        a, p = unwrap(board["hand"], slots)
        speed = speeds(board["pulse"], n)
        rows = []
        for b in (0, 1):
            banks = board["sectors"][str(b)]
            require(len(banks["calibrated_temporal"]) == n, "incomplete guide calibrations")
            data = reduce_sector(banks, board["spatial"], speed, n)
            gap = data["rest"]
            require(overlap(gap, clocks[b]), "source and zero-winding hand disagree")
            source_rate = quotient(clocks[b], clocks[1])
            data["guide_to_source_rate_99"] = quotient(quotient(gap, a), source_rate)
            data["padded_to_source_rate_99"] = quotient(quotient(gap, p), source_rate)
            for key, duration in (("guide_to_source_rate_99", slots), ("padded_to_source_rate_99", 2*slots)):
                bound = data[key]
                require(bound[0] <= 1/duration <= bound[1] < 1, "physical calendar ratio failed")
            rows.append(data)
        result.append({"n": n, "slots": slots, "positive_rest_light_over_heavy_99":
                       quotient(rows[1]["rest"], rows[0]["rest"]),
                       "material_time": a, "padded_time": p, "sectors": rows})
    require([row["n"] for row in result] == [8,16,32], "board series incomplete")
    return {"seed": lab["seed"], "clock_gaps": clocks, "source_coincidences": sources, "boards": result}


def reduce_all(raw):
    require([x["seed"] for x in raw] == [929773, 929797], "expected two independent labs")
    return [reduce_lab(x) for x in raw]


def reduce_arrivals(arrivals, entry):
    require([x["seed"] for x in arrivals] == [929809,929821], "unregistered arrival seeds")
    labs = []
    for lab, earlier in zip(arrivals, entry, strict=True):
        require([case["n"] for case in lab["boards"]] == [8,16,32], "arrival board missing")
        result = []
        for board, calibration in zip(lab["boards"], earlier["boards"], strict=True):
            n = board["n"]
            require(n == len(calibration["owners"]), "board mismatch")
            require(len(board["sectors"]) == 2, "arrival triplet missing")
            rows = []
            for sector, sources in enumerate(board["sectors"]):
                require(set(sources) == {"upper", "lower"}, "arrival source control missing")
                for source, arms in sources.items():
                    require(set(arms) == {"active", "parked"}, "arrival wire control missing")
                    original = calibration["sectors"][str(sector)]["joint_winding_positive_negative_then_nonemission"][source]
                    entry_total = sum(original[:-1])
                    for arm, banks in arms.items():
                        joint = tally(banks["winding_sign"], SOURCE_SHOTS, 2*n+6)
                        pos = tally(banks["owner"], SOURCE_SHOTS, n+6)
                        hits, with_owner = sum(joint[:2*n]), sum(pos[:n])
                        emitted = SOURCE_SHOTS - joint[-1]
                        expected = (1-2**-20)**calibration["primitive_exchanges"]/16
                        require(abs(hits/emitted-expected) <= width(emitted), "wrong original arrival dose")
                        require(abs(hits-with_owner)/SOURCE_SHOTS <= 2*width(SOURCE_SHOTS),
                                "different original-start yields at two receivers")
                        allowed = {1, n-1} if arm == "active" else {0}
                        require({i for i in range(n) if pos[i]} == allowed, "wrong emitted-packet position")
                        for x, y in zip(joint[:2*n], original[:-1], strict=True):
                            require(abs(x/hits-y/entry_total) <= width(hits)+width(entry_total),
                                    "arrival mode population disagrees with the measured preparation")
                        negative = sum(joint[1:2*n:2])
                        require(abs(negative/hits-.5) < width(hits), "arrival sign pairing failed")
                        rows.append({"sector": sector, "source": source, "wire": arm, "births": emitted,
                                     "landed": hits, "negative": negative,
                                     "negative_fraction_99": interval((negative/hits,width(hits))),
                                     "landed_position_counts": {str(i): pos[i] for i in sorted(allowed)}})
            result.append({"n": n, "rows": rows})
        labs.append({"seed": lab["seed"], "boards": result})
    return labs


if __name__ == "__main__":
    raw = json.loads((HERE/"records.json").read_text())
    print(json.dumps({"entry": reduce_all(raw), "one_period":
                      reduce_arrivals(json.loads((HERE/"arrivals.json").read_text()), raw)}, indent=2))
