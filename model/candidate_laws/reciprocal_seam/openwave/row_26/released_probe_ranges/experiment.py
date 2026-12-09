"""Read the guide stations without the source preparation, forecast the withheld records and score both laws."""

import argparse
import hashlib
import json
import math
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from tools.strict_json import load
from .source_map import dump, exact_quadratic

HERE = Path(__file__).resolve().parent
STATIONS = 5
# The apparatus as the stations know it: which two stations hold the release of each visit. The stations
# hold no action value, no source word and no energy.
RELEASE = {"calibration": 1, "held_dwell": 1, "held_outer": 2, "held_outer_dwell": 2}
HELD_ROLES = ("held_dwell", "held_outer", "held_outer_dwell")
# At most two upper singles reach the guide: the released stock and the neutral member of the source.
PATTERNS = sorted(format(mask, "05b") for mask in range(32) if bin(mask).count("1") <= 2)
COPIES, COVERAGE_ERROR, BANK_SEED = 2**30, Q(1, 100), 26120953
ENERGY_REFERENCE = 86


def down(value, digits=10):
    return math.floor(Q(value) * 10**digits) / 10**digits


def up(value, digits=10):
    return math.ceil(Q(value) * 10**digits) / 10**digits


def band(low, high):
    return [down(low), up(high)]


def marked(pattern, station):
    """Whether the pattern shows an upper single at the station, counted from one at the bridge."""
    return pattern[STATIONS - station] == "1"


def inward_reading(outcomes, release, error):
    """n(k) - n(k+1) for the release on stations k and k+1: the population moved toward the source."""
    plus = [p for pattern, p in outcomes.items() if marked(pattern, release) and not marked(pattern, release + 1)]
    minus = [p for pattern, p in outcomes.items() if marked(pattern, release + 1) and not marked(pattern, release)]
    return sum(plus) - sum(minus), (len(plus) + len(minus)) * error


def checked(record, error):
    """One complete station record: every admitted pattern once, probabilities in range, total one."""
    if set(record) != {"id", "cohort", "role", "standard", "outcomes"}:
        raise ValueError(f"{record.get('id')}: unexpected fields")
    if record["role"] not in RELEASE:
        raise ValueError(f"{record['id']}: unknown visit")
    outcomes = {pattern: Q(str(p)) for pattern, p in record["outcomes"].items()}
    if sorted(outcomes) != PATTERNS:
        raise ValueError(f"{record['id']}: the station record is incomplete")
    if any(p < -error or p > 1 + error for p in outcomes.values()) or abs(sum(outcomes.values()) - 1) > len(PATTERNS) * error:
        raise ValueError(f"{record['id']}: the outcomes are no probabilities")
    return outcomes


def quotient(top, top_error, bottom, bottom_error):
    """Interval of top / bottom for a bottom resolved above zero."""
    if bottom - bottom_error <= 0:
        raise ValueError("The two standards do not differ at this visit")
    corners = [(top + s * top_error) / (bottom + r * bottom_error) for s in (-1, 1) for r in (-1, 1)]
    return min(corners), max(corners)


def read_blind(observations):
    """Read every hidden cohort from its calibration visit and the two standards.

    The reader receives the allowance, a token that joins the visits of one preparation, the name of each
    visit, the two standard labels and the complete station records. It receives no source word, no weighed
    energy, no action and no record of a hidden cohort at a held visit. The reading law is the contact law:
    a record is the mixture of the two standards in the proportion f of copies whose neutral member sits
    at the contact home. The law is applied to every pattern of the record: the calibration record has to be
    that mixture in all sixteen patterns, and the forecast of a withheld record names all sixteen.
    """
    error = Q(str(observations["probability_allowance"]))
    visits = {}
    for record in observations["records"]:
        outcomes = checked(record, error)
        panel = visits.setdefault(record["cohort"], {"standard": record["standard"], "roles": {}})
        if record["role"] in panel["roles"] or panel["standard"] != record["standard"]:
            raise ValueError(f"{record['id']}: repeated or inconsistent visit")
        panel["roles"][record["role"]] = (record["id"], outcomes)
    standards = {}
    for cohort, panel in visits.items():
        if panel["standard"] is None:
            if set(panel["roles"]) != {"calibration"}:
                raise ValueError(f"{cohort}: a hidden cohort shows a held visit")
        elif panel["standard"] in ("reference", "contact") and panel["standard"] not in standards:
            if set(panel["roles"]) != set(RELEASE):
                raise ValueError(f"{cohort}: a standard misses a visit")
            standards[panel["standard"]] = panel["roles"]
        else:
            raise ValueError(f"{cohort}: unknown or repeated standard")
    if set(standards) != {"reference", "contact"}:
        raise ValueError("The reader needs both standards")
    reference, contact = standards["reference"], standards["contact"]

    def span(role):
        """Standard minus reference of the inward reading at one visit, with its allowance."""
        (_, low), (_, high) = reference[role], contact[role]
        a, ea = inward_reading(low, RELEASE[role], error)
        b, eb = inward_reading(high, RELEASE[role], error)
        return a, ea, b - a, ea + eb

    base, base_error, step, step_error = span("calibration")
    profile = {}
    for name, outer, inner in (("calibration_dwell", "held_outer", "calibration"), ("longer_dwell", "held_outer_dwell", "held_dwell")):
        _, _, top, top_error = span(outer)
        _, _, bottom, bottom_error = span(inner)
        profile[name] = band(*quotient(top, top_error, bottom, bottom_error))
    readings = {}
    for cohort, panel in sorted(visits.items()):
        if panel["standard"] is not None:
            continue
        record_id, outcomes = panel["roles"]["calibration"]
        value, value_error = inward_reading(outcomes, RELEASE["calibration"], error)
        low, high = quotient(value - base, value_error + base_error, step, step_error)

        def mixture(role):
            """Band of every pattern for a mixture of the standards in a proportion between low and high."""
            bands = {}
            for pattern in PATTERNS:
                ends = [(1 - f) * reference[role][1][pattern] + f * contact[role][1][pattern] for f in (low, high)]
                bands[pattern] = band(min(ends) - 2 * error, max(ends) + 2 * error)      # the standards and the record
            return bands
        for pattern, (floor, ceiling) in mixture("calibration").items():
            if not floor <= outcomes[pattern] <= ceiling:
                raise ValueError(f"{record_id}: the calibration record is no mixture of the two standards")
        forecasts = {role: mixture(role) for role in HELD_ROLES}
        readings[cohort] = {"cohort": cohort, "calibration_id": record_id, "inward": band(value - value_error, value + value_error),
                            "contact_fraction": band(low, high), "forecasts": forecasts}
    return {"standard_step": band(step - step_error, step + step_error), "second_over_first_release": profile,
            "cohorts": readings}


def digest(salt, *parts):
    return hashlib.sha256(json.dumps([salt, *parts], separators=(",", ":")).encode()).hexdigest()[:12]


def check_key(observations, withheld, key):
    """The setting key has to name every record, and the reader's file may hold no held visit of a hidden cohort."""
    settings = {row["id"]: row for row in key["records"]}
    seen = [row["id"] for row in (*observations["records"], *withheld["records"])]
    if sorted(seen) != sorted(settings) or len(set(seen)) != len(seen) or len(settings) != len(key["records"]):
        raise ValueError("Observation and setting records differ")
    expected_visits = {(name, role) for name in key["cohorts"] for role in RELEASE}
    if {(row["name"], row["role"]) for row in settings.values()} != expected_visits:
        raise ValueError("Every enrolled cohort requires its calibration and all three withheld or standard visits")
    for name, spec in key["cohorts"].items():
        if spec["token"] != digest(key["salt"], "cohort", name):
            raise ValueError(f"{name}: the cohort token is no salted digest of its name")
    for source, visible in ((observations, True), (withheld, False)):
        for record in source["records"]:
            row = settings[record["id"]]
            spec = key["cohorts"][row["name"]]
            role = key["roles"][row["role"]]
            if record["id"] != digest(key["salt"], row["name"], row["role"]):
                raise ValueError(f"{record['id']}: the record and its setting differ: the name is no salted digest of the setting")
            if record["cohort"] != spec["token"] or row["cohort"] != spec["token"]:
                raise ValueError(f"{record['id']}: the record and its setting differ in the cohort token")
            if record["role"] != row["role"]:
                raise ValueError(f"{record['id']}: the record and its setting differ in the visit")
            if record["standard"] != spec["standard"]:
                raise ValueError(f"{record['id']}: the record and its setting differ in the standard label")
            if (row["packet"], row["action"]) != (role["packet"], role["action"]) or role["packet"] != RELEASE[row["role"]]:
                raise ValueError(f"{record['id']}: the record and its setting differ in the release or the action")
            if visible != (spec["standard"] is not None or row["role"] == "calibration"):
                raise ValueError(f"{record['id']}: a held record lies in the wrong file")
    return settings


def check_replay(key, replay):
    """The setting key and the law replay have to name the same homes and the same preparations."""
    if key["basis"] != replay["neutral_basis"] or key["contact_home"] != replay["contact_home"]:
        raise ValueError("The setting key and the law replay name different homes")
    energy = [[Q(v) for v in row] for row in replay["complete_material_energy"]]
    at = key["basis"].index(key["contact_home"])
    population = [[Q(i == j == at) for j in range(4)] for i in range(4)]
    if set(key["cohorts"]) != set(replay["cohorts"]):
        raise ValueError("The setting key and the law replay hold different cohorts")
    for name, spec in key["cohorts"].items():
        if (str(exact_quadratic(spec["mixture"], energy)), str(exact_quadratic(spec["mixture"], population))) != (
                replay["cohorts"][name]["weighed_energy"], replay["cohorts"][name]["contact_population"]):
            raise ValueError(f"{name}: the setting key and the law replay name different preparations")


def gap(left, right):
    return max(0, left[0] - right[1], right[0] - left[1])


def least_affine_miss(points):
    """Least largest residual of y = a + b x over the points, by the equal-ripple triples of the Chebyshev fit."""
    points = [(Q(x), Q(y)) for x, y in points]
    best = None
    for i, (xi, yi) in enumerate(points):
        for j, (xj, yj) in enumerate(points[i + 1:], i + 1):
            for xk, yk in points[j + 1:]:
                for si, sj, sk in ((1, -1, 1), (1, 1, -1), (-1, 1, 1)):
                    # y - a - b x = s t at the three points: eliminate a, then solve for b and t.
                    m = [[xi - xj, si - sj, yi - yj], [xi - xk, si - sk, yi - yk]]
                    det = m[0][0] * m[1][1] - m[0][1] * m[1][0]
                    if det == 0:
                        continue
                    b = (m[0][2] * m[1][1] - m[0][1] * m[1][2]) / det
                    t = abs((m[0][0] * m[1][2] - m[0][2] * m[1][0]) / det)
                    a = yi - b * xi - si * (m[0][0] * m[1][2] - m[0][2] * m[1][0]) / det
                    worst = max(abs(y - a - b * x) for x, y in points)
                    if worst <= t and (best is None or t < best):
                        best = t
    if best is None:
        raise ValueError("The points fix no affine fit")
    return best


def score(observations, withheld, key, replay, transcripts, readings):
    """Compare the blind readings with the setting key, the withheld records and the weighed energies."""
    settings = check_key(observations, withheld, key)
    check_replay(key, replay)
    error = Q(str(withheld["probability_allowance"]))
    tokens = {spec["token"]: name for name, spec in key["cohorts"].items()}
    hidden = {tokens[token]: reading for token, reading in readings["cohorts"].items()}
    if set(hidden) != {name for name, spec in key["cohorts"].items() if spec["standard"] is None}:
        raise ValueError("The reader did not return every hidden cohort")
    rows, checks = {}, 0
    for record in withheld["records"]:
        setting = settings[record["id"]]
        outcomes = checked(record, error)
        forecast = hidden[setting["name"]]["forecasts"][setting["role"]]
        for pattern in PATTERNS:
            low, high = forecast[pattern]
            if not low <= outcomes[pattern] <= high:
                raise ArithmeticError(f"{record['id']}: a withheld outcome lies outside the forecast of the contact law")
            checks += 1
    for name, reading in sorted(hidden.items()):
        exact = Q(replay["cohorts"][name]["contact_population"])
        low, high = reading["contact_fraction"]
        if not low <= exact <= high:
            raise ArithmeticError(f"{name}: the read fraction misses the population at the contact home")
        rows[name] = {"weighed_energy": replay["cohorts"][name]["weighed_energy"], "contact_population": str(exact),
                      "read_contact_fraction": reading["contact_fraction"], "inward_at_calibration": reading["inward"]}

    # Pairs that the exterior energy, clock and charge records of the weighed source read alike.
    mirror = []
    for left, right in (("contact_side", "mirror_side"), ("side_aligned", "mirror_aligned")):
        if replay["cohorts"][left]["weighed_energy"] != replay["cohorts"][right]["weighed_energy"]:
            raise ArithmeticError("A mirror pair has two weighed energies")
        distance = gap(hidden[left]["inward"], hidden[right]["inward"])
        if distance <= 0:
            raise ArithmeticError(f"{left}/{right}: the released stock does not separate the mirror pair")
        mirror.append({"pair": [left, right], "weighed_energy": replay["cohorts"][left]["weighed_energy"],
                       "inward_gap": down(distance), "least_miss_of_any_law_of_the_exterior_records": down(Q(str(distance)) / 2)})
    # Pairs of unequal weighed energy that the released stock reads alike.
    equal = []
    for left, right in (("birth", "mirror_side"), ("side_aligned", "side_reversed")):
        shift = Q(replay["cohorts"][left]["weighed_energy"]) - Q(replay["cohorts"][right]["weighed_energy"])
        if not shift or gap(hidden[left]["inward"], hidden[right]["inward"]) > 0:
            raise ArithmeticError(f"{left}/{right}: the pair is not an equal reading at unequal energy")
        worst = Q(0)
        for role in HELD_ROLES:
            a, b = (next(r for r in withheld["records"] if settings[r["id"]]["name"] == name and r["role"] == role)
                    for name in (left, right))
            worst = max(worst, *(abs(Q(str(a["outcomes"][p])) - Q(str(b["outcomes"][p]))) for p in PATTERNS))
        if worst > 2 * error:
            raise ArithmeticError(f"{left}/{right}: the withheld records differ")
        equal.append({"pair": [left, right], "energy_difference": str(shift), "largest_record_difference": float(worst)})

    # A law of the weighed energy alone: reading = reference + coupling * (energy - 86). Each cohort whose
    # energy differs from the reference names the coupling it needs.
    reference = next(r for r in observations["records"] if r["standard"] == "reference" and r["role"] == "calibration")
    zero = inward_reading(checked(reference, error), 1, error)[0]
    couplings = {}
    for name, reading in sorted(hidden.items()):
        shift = Q(replay["cohorts"][name]["weighed_energy"]) - ENERGY_REFERENCE
        centre = (Q(str(reading["inward"][0])) + Q(str(reading["inward"][1]))) / 2 - zero
        couplings[name] = None if shift == 0 else float(round(centre / shift, 8))
    if not (couplings["side_aligned"] < -0.1 and couplings["side_reversed"] > 0.1 and abs(couplings["birth"]) < 0.0001):
        raise ArithmeticError("The couplings of an energy law lost their spread")
    # The best affine law of the weighed energy, with a free offset and a free coupling, over the eight cohorts.
    affine = least_affine_miss([(Q(replay["cohorts"][name]["weighed_energy"]),
                                 (Q(str(reading["inward"][0])) + Q(str(reading["inward"][1]))) / 2)
                                for name, reading in hidden.items()])

    def inward(bench, packet, action, arm):
        return transcripts[bench][str(packet)][action]["inward"][arm][arm][0]
    basis = key["basis"]
    a_home, a_contact, a_birth, a_mirror = (basis.index(owner) for owner in
                                            (basis[0], key["contact_home"], basis[2], basis[3]))
    short, calibration = "1/32", key["roles"]["calibration"]["action"]
    actions = list(transcripts["held"]["1"])

    def step(bench, packet, action):
        """The reader's observable: the inward reading of the contact standard minus that of the home standard."""
        return inward(bench, packet, action, a_contact) - inward(bench, packet, action, a_home)

    def added(packet, action):
        """The station check minus the held bench on the home word: a contrast that the controller alone can form."""
        return inward("station_check", packet, action, a_home) - inward("held", packet, action, a_home)

    def leading(bench):
        """Exact leading coefficients of the standard step at the three releases, from the law replay."""
        cells = replay["benches"][bench]["second_derivative"]
        return [str(Q(cells[k][a_contact][a_contact]) - Q(cells[k][a_home][a_home])) for k in ("1", "2", "3")]

    def profile_of(change):
        return {"at_releases_1_2_3": [down(change(k, short), 12) for k in (1, 2, 3)],
                "second_over_first_by_action": {action: down(change(2, action) / change(1, action), 8) for action in actions},
                "third_over_first_by_action": {action: down(change(3, action) / change(1, action), 8) for action in actions}}
    with_minus_without = [str(Q(replay["benches"]["station_check"]["second_derivative"][k][a_home][a_home])
                              - Q(replay["benches"]["held"]["second_derivative"][k][a_home][a_home])) for k in ("1", "2", "3")]
    profile = {
        "action": short,
        "inverse_square_second_over_first": 0.25,
        "registered": {"label": "the standard step of the registered held bench",
                       "leading_coefficients": leading("held"), **profile_of(lambda k, a: step("held", k, a))},
        "read_second_over_first": readings["second_over_first_release"],
        "planted_tail": {"label": "the standard step under the planted tail, a source-dependent term outside the declared form",
                         "leading_coefficients": leading("planted_tail"),
                         **profile_of(lambda k, a: step("planted_tail", k, a))},
        "station_check": {"label": "an on-site term the same for every source word: a check of the station instrument",
                          "leading_coefficients_with_minus_without": with_minus_without,
                          "with_minus_without_on_the_home_word": profile_of(added),
                          "standard_step_leading_coefficients": leading("station_check"),
                          "standard_step": profile_of(lambda k, a: step("station_check", k, a))},
    }
    low, high = readings["second_over_first_release"]["calibration_dwell"]
    registered, tail = profile["registered"], profile["planted_tail"]
    if not (high < 0.05 and registered["second_over_first_by_action"][short] < 0.001
            and registered["leading_coefficients"] == ["35/2", "0", "0"]
            and tail["leading_coefficients"] == ["35/2", "35/8", "35/18"]
            and abs(tail["second_over_first_by_action"][short] - 0.25) < 0.01
            and abs(tail["third_over_first_by_action"][short] - 1 / 9) < 0.005
            and tail["second_over_first_by_action"][calibration] - high > 0.25
            and profile["station_check"]["standard_step_leading_coefficients"] == ["35/2", "0", "0"]
            and with_minus_without == ["35/2", "35/8", "35/18"]
            and step("held", 1, short) > 0.008):
        raise ArithmeticError("The release profile or its planted control changed")
    controls = {
        "shutter_largest_difference_between_opening_words": max(
            abs(v - row[0]) for packet in transcripts["shutter"].values() for entry in packet.values()
            for row in entry["stations"] for v in row),
        "mirror_guide_follows_mirror_home": all(
            abs(inward("mirror", 1, action, a_mirror) - inward("held", 1, action, a_contact)) < 1e-12
            and abs(inward("mirror", 1, action, a_contact) - inward("held", 1, action, a_home)) < 1e-12 for action in actions),
        "half_load_step_at_calibration": down(inward("half_load", 1, "1/8", a_contact) - inward("half_load", 1, "1/8", a_home)),
        "registered_step_at_calibration": down(inward("held", 1, "1/8", a_contact) - inward("held", 1, "1/8", a_home)),
    }
    # With the source held the bridge stays live: the neutral member at the contact home crosses onto the guide.
    contact_standard = next(r for r in observations["records"] if r["standard"] == "contact" and r["role"] == "calibration")
    patterns = checked(contact_standard, Q(str(observations["probability_allowance"])))
    alone = Q(replay["source_alone_inward_first_release"][calibration])
    member = {"contact_standard_two_upper_singles_at_calibration": down(sum(
                  p for pattern, p in patterns.items() if pattern.count("1") == 2), 6),
              "source_alone_inward_at_calibration": replay["source_alone_inward_first_release"][calibration],
              "source_alone_over_standard_step": down(alone / Q(str(step("held", 1, calibration))), 6)}
    if controls["shutter_largest_difference_between_opening_words"] > 1e-12 or not controls["mirror_guide_follows_mirror_home"]:
        raise ArithmeticError("A control changed")
    # Amplitudes (3, 4)/5 and (3, -4)/5 on the home word and the contact word differ by four times their product
    # times the real element of the inward operator between the two words.
    released = {}
    for action in ("1/32", "1/8", "1/2"):
        coherence = transcripts["released"]["1"][action]["inward"][a_home][a_contact][0]
        aligned = 4 * Q(3, 5) * Q(4, 5) * Q(str(coherence))
        released[action] = {
            "home": down(inward("released", 1, action, a_home) - inward("held", 1, action, a_home), 12),
            "contact": down(inward("released", 1, action, a_contact) - inward("held", 1, action, a_contact), 12),
            "birth_minus_mirror": down(inward("released", 1, action, a_birth) - inward("released", 1, action, a_mirror), 12),
            "coherence_home_contact": coherence,
            "aligned_minus_reversed": down(aligned, 9),
            "aligned_minus_reversed_over_standard_step": down(aligned / Q(str(step("held", 1, action))), 6)}
    return {
        "withheld_outcomes_inside_forecast": checks, "cohorts": rows,
        "mirror_pairs": mirror, "equal_readings_at_unequal_energy": equal,
        "coupling_needed_by_an_energy_law": couplings,
        "least_miss_of_an_affine_law_of_the_weighed_energy": down(affine),
        "release_profile": profile, "controls": controls, "source_member_on_the_guide": member,
        "released_source_minus_held_source": released,
    }


def draw(observations, withheld, seed=BANK_SEED, copies=COPIES):
    """Seeded multinomial draws of every record from its computed outcome law, with one Hoeffding allowance."""
    rng = np.random.default_rng(seed)
    total = len(observations["records"]) + len(withheld["records"])
    allowance = math.sqrt(math.log(2 * total * len(PATTERNS) / float(COVERAGE_ERROR)) / (2 * copies))
    out = []
    for source in (observations, withheld):
        records = []
        for record in source["records"]:
            p = np.clip(np.array([record["outcomes"][pattern] for pattern in PATTERNS], dtype=float), 0, None)
            counts = rng.multinomial(copies, p / p.sum())
            records.append({**record, "outcomes": {pattern: int(n) / copies for pattern, n in zip(PATTERNS, counts, strict=True)}})
        out.append({**source, "probability_allowance": up(allowance, 9), "records": records})
    return out


def run():
    observations, withheld, key, replay, transcripts = (load(HERE / name) for name in (
        "observations.json", "withheld.json", "setting-key.json", "law-replay.json", "transcripts.json"))
    readings = read_blind(observations)
    scoring = score(observations, withheld, key, replay, transcripts, readings)
    drawn, drawn_withheld = draw(observations, withheld)
    bank = read_blind(drawn)
    bank_score = score(drawn, drawn_withheld, key, replay, transcripts, bank)
    return {
        "readings": readings, "scoring": scoring,
        "draws": {"label": "seeded draws from the computed outcome law; they test the resolution of the reader",
                  "seed": BANK_SEED, "copies_per_record": COPIES, "simultaneous_coverage_error": str(COVERAGE_ERROR),
                  "probability_allowance": drawn["probability_allowance"],
                  "read_contact_fraction": {name: row["read_contact_fraction"] for name, row in bank_score["cohorts"].items()},
                  "widest_fraction_interval": up(max(row["read_contact_fraction"][1] - row["read_contact_fraction"][0]
                                                     for row in bank_score["cohorts"].values()), 6),
                  "withheld_outcomes_inside_forecast": bank_score["withheld_outcomes_inside_forecast"],
                  "mirror_pair_gaps": [row["inward_gap"] for row in bank_score["mirror_pairs"]],
                  "second_over_first_release": bank["second_over_first_release"]},
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    target = HERE / "result.json"
    if args.verify or args.write:
        result = run()
        if args.write:
            target.write_text(dump(result), encoding="utf-8", newline="\n")
        elif not matches(target, result):
            raise SystemExit("The readings differ from their receipt")
    else:
        for cohort, row in read_blind(load(HERE / "observations.json"))["cohorts"].items():
            print(cohort, "contact fraction", row["contact_fraction"])
