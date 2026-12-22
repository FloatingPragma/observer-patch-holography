"""Compare the information in a stopping time with the joint record accumulated up to it."""

import gzip
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
LN2 = math.log(2)
PRIORS = (1 / 3, 1 / 2)


def info(a, b):
    total = a + b
    if not total:
        return 0.0
    return 0.5 * sum(x * math.log(2 * x / total) for x in (a, b) if x)


def scores(lr):
    p = 1 / (1 + math.exp(-abs(lr)))
    return LN2 + sum(z * math.log(z) for z in (p, 1 - p) if z)


def exact(kappa, cap):
    live = [[1.0], [1.0]]
    whole = timing = 0.0
    for _ in range(cap):
        following = []
        events = []
        for p, arr in zip(PRIORS, live):
            no = p * (1 - kappa)
            following.append(
                [v * (1 - p) + w * no for v, w in zip(arr + [0.0], [0.0] + arr)]
            )
            events.append([v * p * kappa for v in arr])
        timing += info(*map(sum, events))
        whole += sum(info(a, b) for a, b in zip(*events))
        live = following
    survives = [sum(a) for a in live]
    duration = 0.0 if kappa == 0 else timing + info(*survives)
    unfinished = 1.0 if kappa == 0 else sum(survives) / 2
    return duration, whole + sum(info(a, b) for a, b in zip(*live)), unfinished


def bank_read(banks, pair, q, cap, trials, cal_n, error, dkw):
    kappa = q * 8 / 9
    observed = []
    for bank in banks:
        if abs(bank["calibration_clicks"] / cal_n - q) > math.sqrt(
            math.log(48 / 0.01) / (2 * cal_n)
        ):
            raise ValueError("Independent click calibration failed")
        estimates = [0.0, 0.0]
        for p, arm in zip(PRIORS, bank["arms"]):
            rows = arm["counts"]
            total = sum(v[-1] for v in rows)
            times = [0] * cap
            if total != trials:
                raise ValueError("Missing held clock trials")
            for n, k, stop, count in rows:
                assert 0 <= k <= n <= cap and (n == cap or stop == 1)
                if stop:
                    times[n - 1] += count
                log_full = k * math.log(2 / 3) + (n - k) * math.log(4 / 3)
                log_time = (n - int(stop)) * math.log1p(-PRIORS[0] * kappa) - (
                    n - int(stop)
                ) * math.log1p(-PRIORS[1] * kappa)
                if stop:
                    log_time += math.log(2 / 3)
                for j, lr in enumerate((log_time, log_full)):
                    estimates[j] += count * scores(lr) / (2 * trials)
            cdf = 0.0
            for n, v in enumerate(times, 1):
                cdf += v / trials
                if abs(cdf - (1 - (1 - p * kappa) ** n)) > dkw:
                    raise ValueError(
                        "Stopped-time observations reject the physical clock"
                    )
            offers, negs, booked, hits = arm["offers_ABnegative_booked_clicks"]
            assert hits == sum(times) and 0 <= hits <= booked <= negs <= offers
            assert offers == sum(n * m for n, k, stop, m in rows)
            assert negs == sum(k * m for n, k, stop, m in rows)
        if max(abs(a - b) for a, b in zip(estimates, pair[:2])) > error:
            raise ValueError("Independent complete-record information score failed")
        observed.append(estimates)
    return observed


def analyse():
    rec = json.loads(gzip.decompress((HERE / "clock-records.json.gz").read_bytes()))
    cap, n = rec["cap"], rec["trials_per_arm"]
    ntest = 4 * len(rec["banks"])
    err = LN2 * math.sqrt(math.log(2 * ntest / 0.01) / (4 * n))
    dkw = math.sqrt(math.log(4 * ntest / 0.01) / (2 * n))
    rates = {}
    for key, banks in rec["banks"].items():
        q = float(key)
        pair = exact(q * 8 / 9, cap)
        empir = bank_read(banks, pair, q, cap, n, rec["calibration_trials"], err, dkw)
        rates[key] = {
            "clock_only": pair[0],
            "all_marks": pair[1],
            "unfinished_fraction": pair[2],
            "estimates": empir,
        }
    screens = {}
    for level, counts in rec["gate_census"].items():
        total = sum(counts.values())
        summ = []
        for band in range(2):
            values = [0.0] * 3
            zero = 0
            for cls, num in counts.items():
                q = rec["meter_click_probabilities"][f"{cls}.{band}"]
                vals = rates[str(q)]
                if q == 0:
                    zero += num
                for j, f in enumerate(
                    ("clock_only", "all_marks", "unfinished_fraction")
                ):
                    values[j] += num / total * vals[f]
            summ.append(
                {
                    "duration_nats_per_triangle": 1.5 * values[0],
                    "all_marks_nats_per_triangle": 1.5 * values[1],
                    "unfinished_probability_by_cap": values[2],
                    "silent_gateways": zero,
                }
            )
        screens[level] = {"gateways": total, "clock_triplets": summ}
    bound = 1.5 * (exact(1.0, 128)[0] + LN2 * 0.5 * ((2 / 3) ** 128 + 0.5**128))
    assert all(
        s["duration_nats_per_triangle"] <= bound + 1e-12
        for lev in screens.values()
        for s in lev["clock_triplets"]
    )
    return {
        "chronometers": rates,
        "formation": screens,
        "joint_information_error_per_gate_99": err,
        "joint_CDF_error_99": dkw,
        "universal_first_click_duration_upper_nats_per_triangle": bound,
        "cap": cap,
        "shots_per_source_arm_per_bank": n,
    }


if __name__ == "__main__":
    print(json.dumps(analyse(), indent=2))
