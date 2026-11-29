"""Reconstruct the work account from counts with the Python standard library."""

import cmath
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
PAIR_INDICES = ((0, 1), (0, 2), (1, 2))
# One union bound covers all elementary scalar estimates and their controls.
MAX_MEANS = 16384
ERROR = 0.01


def hbound(shots):
    return math.sqrt(math.log(2 * MAX_MEANS / ERROR) / (2 * shots))


def check_bank(values, shots):
    if any(not isinstance(n, int) or n < 0 for n in values) or sum(values) != shots:
        raise ValueError("Invalid count bank or missing original starts")


def rung(counts):
    return sum(n * i for i, n in enumerate(counts)) / sum(counts)


def reconstruct(counts):
    means = {key: rung(values) for key, values in counts.items()}
    work = [[0j] * 3 for _ in range(3)]
    for i in range(3):
        work[i][i] = means[str(i)] - i
    for i, j in PAIR_INDICES:
        middle = (means[str(i)] + means[str(j)]) / 2
        element = complex(means[f"x{i}{j}"] - middle, middle - means[f"y{i}{j}"])
        work[i][j], work[j][i] = element, element.conjugate()
    return work


def det3(a):
    return (
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    )


def verify_roots(matrix, roots):
    if len(roots) != 3 or sorted(roots) != roots:
        raise ValueError("Unordered calibrated meter readings")
    trace = sum(matrix[i][i].real for i in range(3))
    trace2 = sum(abs(x) ** 2 for row in matrix for x in row)
    errors = (
        sum(roots) - trace,
        sum(x * x for x in roots) - trace2,
        math.prod(roots) - det3(matrix),
    )
    if max(abs(x) for x in errors) > 2e-10:
        raise ValueError("Signed meter readings disagree with independent calibration")


def active(code):
    return (code >> 2) + ((code >> 1) & 1) > 2 * (code & 1)


def stopped(entries, roots, n, stop):
    seen = set()
    count, net = 0, 0.0
    for key, shots in entries:
        if (
            key in seen
            or not 0 <= key < (8**stop) * 10
            or not isinstance(shots, int)
            or shots <= 0
        ):
            raise ValueError("Invalid stopped event")
        seen.add(key)
        codes, item = divmod(key, 10)
        if active(codes % 8) != (item != 9):
            raise ValueError("Active and parked events mixed")
        if item != 9:
            a, b = divmod(item, 3)
            net += (roots[a] + roots[b]) * shots
        count += shots
    if count != n:
        raise ValueError("Stopped acquisition lost starts")
    return net / n


def previous_total(entries, n):
    seen = set()
    ret = 0
    for key, shots in entries:
        if (
            key in seen
            or not 0 <= key < 8 * 8 * 27
            or not isinstance(shots, int)
            or shots <= 0
        ):
            raise ValueError("Invalid three-dial event")
        seen.add(key)
        a, b, c = (key // 9) % 3, (key // 3) % 3, key % 3
        ret += shots * (a + b + c)
    if sum(number for _, number in entries) != n:
        raise ValueError("Three-dial acquisition lost starts")
    return ret / n


def compare_store(receipt, n):
    material = receipt["0"]["material"]
    check_bank(material, n)
    check_bank(receipt["0"]["target_yes_no"], n)
    if receipt["0"]["target_yes_no"] != [n, 0]:
        raise ValueError("Native compensated return failed")
    results = {}
    for width in (1, 65):
        arm = receipt[str(width)]
        joint = arm["material_store"]
        if len(joint) != 3 or any(len(row) != width + 4 for row in joint):
            raise ValueError("Invalid work-store dimensions")
        check_bank([x for row in joint for x in row], n)
        check_bank(arm["target_yes_no"], n)
        mat = [sum(row) for row in joint]
        batt = [sum(row[j] for row in joint) for j in range(width + 4)]
        results[str(width)] = {
            "return": arm["target_yes_no"][0] / n,
            "material_mean": rung(mat),
            "store_gain": rung(batt) - (2 + (width - 1) / 2),
            "rung_distance": max(
                abs(x - y) / n for x, y in zip(mat, material, strict=True)
            ),
        }
    return rung(material), results


def hand(bank, n):
    for counts in bank.values():
        check_bank(counts, n)
    return complex(*[(bank[k][0] - bank[k][1]) / n for k in ("x", "y")])


def analyse(data):
    ncal, nwork, ncheck = (data["shots"][k] for k in ("calibration", "work", "check"))
    nold = data["prior_shots"]
    if data["seeds"] != [729241, 729242] or data["prior_seeds"] != [725211, 725212]:
        raise ValueError("Source or station census changed")
    prior = {
        "labs": data["prior"],
        "seeds": data["prior_seeds"],
        "shape": [8, 8, 3, 3, 3],
        "axes": [
            "first public code",
            "second public code",
            "first-visited donor",
            "common receiver",
            "second-visited donor",
        ],
    }
    prior_bytes = (
        json.dumps(prior, sort_keys=True, separators=(",", ":")) + "\n"
    ).encode()
    if sha256(prior_bytes).hexdigest() != data["prior_raw_sha256"]:
        raise ValueError(
            "The earlier terminal counts disagree with their archival digest"
        )
    expected_loads = {str(a) + str(b) for a in range(3) for b in range(3)} | {
        "0L",
        "L0",
        "LL",
    }
    if len(data["stations"]) != 2 or len(data["prior"]) != 2:
        raise ValueError("Missing station")
    one_q_error = math.sqrt(51) * 2 * hbound(ncal)
    max_missed, wrong, sig, max_background = 0.0, 0, 0, 0.0
    cost_fit = 0.0
    parked_null = 0.0
    protected = 0
    target = []
    selected = []
    sources = []
    clock = []
    per_edge = []
    rows = []
    for station, ports in enumerate(data["stations"]):
        if set(ports) != {"1", "2", "4", "10"}:
            raise ValueError("Incomplete source set")
        for port, read in ports.items():
            if set(read["orders"]) != {"forward", "reverse"} or any(
                set(b) != expected_loads for b in read["orders"].values()
            ):
                raise ValueError("Incomplete order or load set")
            mass_controls = {}
            for label, initial in (
                ("return", 1),
                ("tracial", 1),
                ("cartesian", 1),
                ("cold", 0),
                ("upper", 2),
            ):
                hist = read["preparation"][label]
                check_bank(hist, ncheck)
                mean = rung(hist)
                if abs(mean - initial) > 2 * hbound(ncheck):
                    raise ValueError("Input specificity standard failed")
                mass_controls[label] = round(mean, 7)
                if initial == 1:
                    max_background = max(max_background, abs(mean - 1))
            sources.append({"station": station, "port": port, "means": mass_controls})
            steps = {}
            for state in ("return", "tracial"):
                a, b = [
                    hand(read["clock"][state][stop], ncheck) for stop in ("0", "64")
                ]
                rad = math.sqrt(2) * 2 * hbound(ncheck)
                if state == "return":
                    if min(abs(a), abs(b)) <= rad:
                        raise ValueError("Raw hand unresolved")
                    change = cmath.phase(b * a.conjugate())
                    error = math.asin(rad / abs(a)) + math.asin(rad / abs(b))
                    if abs(change) <= error:
                        raise ValueError("A stationary raw clock remains compatible")
                    steps[state] = [round(change, 7), round(error, 7)]
                else:
                    if max(abs(a), abs(b)) > rad:
                        raise ValueError("Tracial hand resolved")
                    steps[state] = [round(max(abs(a), abs(b)), 7), round(rad, 7)]
            clock.append({"station": station, "port": port, **steps})
            meters = {}
            for edge, arm in read["edges"].items():
                cal = arm["active_calibration"]
                for values in cal["counts"].values():
                    check_bank(values, ncal)
                roots = cal["readings"]
                verify_roots(reconstruct(cal["counts"]), roots)
                if max(abs(roots[0] + roots[2]), abs(roots[1])) > 2 * one_q_error:
                    raise ValueError("Spin-one work spectrum unresolved")
                meters[edge] = roots
                effects = {}
                for stock in ("return", "cold", "upper"):
                    native, stores = compare_store(arm["recoil"][stock], ncheck)
                    if stock == "return":
                        fractions = [stores[str(k)]["return"] for k in (1, 65)]
                        target.append(fractions)
                        effects["unfiltered_compensated_return"] = list(
                            map(lambda x: round(x, 8), fractions)
                        )
                    else:
                        initial = 0 if stock == "cold" else 2
                        jj = arm["recoil"][stock]["1"]["material_store"]
                        if any(
                            ret and m + b != initial + 2
                            for m, row in enumerate(jj)
                            for b, ret in enumerate(row)
                        ):
                            raise ValueError(
                                "Sharp-input work conservation failed on an individual trial"
                            )
                        protected += ncheck
                        for width in (1, 65):
                            if stores[str(width)]["rung_distance"] > 2 * hbound(ncheck):
                                raise ValueError(
                                    "Work pointer changed a sharp-input rung distribution"
                                )
                        mis = abs((native - initial) + stores["1"]["store_gain"])
                        cost_fit = max(cost_fit, mis)
                        if mis > 6 * hbound(ncheck):
                            raise ValueError("Native turn and recoil readings disagree")
                        effects[stock] = [
                            round(native - initial, 8),
                            round(stores["1"]["store_gain"], 8),
                        ]
                per_edge.append(
                    {"station": station, "port": port, "donor": edge, **effects}
                )
            for name, banks in read["orders"].items():
                path = read["path"] if name == "forward" else read["path"][::-1]
                sides = [meters[str(path[j])] for j in (0, 2)]
                span = sum(2 * (max(0, m[-1]) - min(0, m[0])) for m in sides)
                interval = 4 * one_q_error + span * hbound(nwork) + 6 * hbound(nold)
                for load, stops in banks.items():
                    initial = sum(1 if label == "L" else int(label) for label in load)
                    old = data["prior"][station][port]
                    terminal = (
                        previous_total(old[name + "/native"][load], nold) - initial
                    )
                    parked = (
                        previous_total(old[name + "/parked_turn"][load], nold) - initial
                    )
                    parked_null = max(parked_null, abs(parked))
                    if abs(parked) > 6 * hbound(nold):
                        raise ValueError("The unrotated material budget failed")
                    readings = [
                        stopped(stops[j], sides[j], nwork, j + 1) for j in range(2)
                    ]
                    prediction = sum(readings)
                    residual = terminal - prediction
                    max_missed = max(max_missed, abs(residual))
                    if abs(residual) > interval:
                        raise ValueError(
                            "The work readout fails the independent terminal measurement"
                        )
                    wrong += abs(terminal + prediction) > interval
                    sig += abs(terminal) > 6 * hbound(nold) and abs(
                        prediction
                    ) > interval - 6 * hbound(nold)
                    record = {
                        "station": station,
                        "port": port,
                        "order": name,
                        "load": load,
                        "contact_work": [round(x, 8) for x in readings],
                        "work": round(prediction, 8),
                        "terminal_excess": round(terminal, 8),
                        "residual": round(residual, 8),
                        "simultaneous_radius": round(interval, 8),
                    }
                    rows.append(record)
                    if load == "LL":
                        selected.append(record)
    if not wrong or not sig:
        raise ValueError("Signed response is unresolved on all settings")
    if not all(s65 - s1 > 2 * hbound(ncheck) for s1, s65 in target):
        raise ValueError("Coherent-store improvement unresolved on a source")
    return {
        "schema": "mv.native.turn.work.v1",
        "rows_checked": len(rows),
        "signed_active_responses": sig,
        "sign_reversal_rejections": wrong,
        "max_absolute_residual_rungs": round(max_missed, 8),
        "max_parked_drift": round(parked_null, 8),
        "radius_range_rungs": [
            min(x["simultaneous_radius"] for x in rows),
            max(x["simultaneous_radius"] for x in rows),
        ],
        "fixed_posting_input_control": per_edge,
        "exact_sharp_store_starts": protected,
        "max_sharp_native_vs_recoil_mean_residual": round(cost_fit, 8),
        "sharp_store_return_range": [
            round(min(v[0] for v in target), 8),
            round(max(v[0] for v in target), 8),
        ],
        "coherent_store_return_range": [
            round(min(v[1] for v in target), 8),
            round(max(v[1] for v in target), 8),
        ],
        "source_means": sources,
        "max_real_or_tracial_input_drift_from_one": round(max_background, 8),
        "clock": clock,
        "live_pairs": selected,
        "all_separated_loads": rows,
        "interpretation": {
            "OW-02": "Partial. Mean drive work on the chosen three-rung material dials is accounted for. This angular dial gives one expected rung for every real and tracial input. A source-specific localized rest energy and independent prediction remain open.",
            "OW-03": "Partial. The same dial mean coexists with a rotating hand and a tracial null. A constant per occupied source cancels from every stopped turn-work operator. The absolute mass side of the rest-clock relation remains open.",
        },
    }


def display(result):
    return (
        f"{result['rows_checked']} budgets, maximum residual {result['max_absolute_residual_rungs']:.6f} rungs; "
        f"reversed-work rejections {result['sign_reversal_rejections']}. "
        f"Sharp / coherent store compensated-return ranges {result['sharp_store_return_range']} / {result['coherent_store_return_range']}."
    )


if __name__ == "__main__":
    raw = gzip.decompress((HERE / "records.json.gz").read_bytes())
    result = analyse(json.loads(raw))
    result["counts_sha256"] = sha256(raw).hexdigest()
    if result != json.loads((HERE / "results.json").read_text()):
        raise SystemExit("Stored result differs from decoded observer counts")
    print(display(result))
