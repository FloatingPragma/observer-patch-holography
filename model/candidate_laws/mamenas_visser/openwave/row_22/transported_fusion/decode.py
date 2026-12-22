"""Decode raw joint link/transport/terminal signs without importing the producer."""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
# All unconditional/conditional means of the two stations, including odd-only reads.
LOG_BUDGET = math.log(2 * 2048 / .01)


def one(counts, sequential, odd_only, shots):
    n = 4 if sequential else 2
    width = 5+2*n
    assert len(counts) == 4*width and min(counts) >= 0 and sum(counts) == shots
    sums = [0]*n
    weights = []
    all_arrivals = 0
    for i in range(4):
        row = counts[i*width:(i+1)*width]
        weights.append(sum(row))
        # Declined AA/BB (3); then [stayed, arrived terminal bins] per transfer sign.
        arrivals = [u+v for u, v in zip(row[4:4+n], row[5+n:5+2*n])]
        all_arrivals += sum(arrivals)
        if not odd_only or i in (1, 3):
            sums = [a+b for a,b in zip(sums, arrivals)]
    count = sum(sums)
    signs = (1, -1, -1, 1) if sequential else (1, -1)
    mean = sum(s*c for s,c in zip(signs, sums))/count
    radius = math.sqrt(2*LOG_BUDGET/count)
    return mean, radius, count, all_arrivals, (weights[1]+weights[3])/shots


def decode(doc):
    shots = doc["shots"]
    out = {}
    for st, station in doc["stations"].items():
        bank = station["counts"]
        assert len(bank) == 48
        rows = {}
        for route in doc["gateway_labels"]:
            for sample in ("pin", "vacancy", "vacancy_pin_post"):
                for ref in ("pin", "vacancy"):
                    for odd_only in (False, True):
                        res = [one(bank[f"{route}/{sample}/{ref}/{name}"], name=="AB_then_BC", odd_only, shots)
                               for name in ("AB","AC","BC","AB_then_BC")]
                        assert all(abs(x[3]/shots-1/18) < math.sqrt(LOG_BUDGET/(2*shots)) for x in res)
                        a,b,c,t = res
                        p = (1-a[0]-b[0]-c[0]+2*t[0])/6
                        error = (a[1]+b[1]+c[1]+2*t[1])/6
                        rows[f"{route}/{sample}/{ref}/{'odd' if odd_only else 'all'}"] = {
                            "AB_sign": [a[0], a[1]], "three_cycle": [t[0], t[1]],
                            "antisymmetric_probability": [p, error], "all_arrivals_sequence": t[3],
                            "selected_arrivals_sequence": t[2], "written_odd_frequency_sequence": t[4]}
        for route in doc["gateway_labels"]:
            for sub in ("all","odd"):
                pin = rows[f"{route}/pin/pin/{sub}"]
                vac = rows[f"{route}/vacancy/pin/{sub}"]
                clamped = rows[f"{route}/vacancy_pin_post/pin/{sub}"]
                assert abs(clamped["written_odd_frequency_sequence"]-pin["written_odd_frequency_sequence"]) < 1e-6
                for key in ("AB_sign","three_cycle","antisymmetric_probability"):
                    x, control = pin[key], clamped[key]
                    assert abs(x[0]-control[0]) > x[1]+control[1]
                    x, y = pin[key], vac[key]
                    assert abs(x[0]-y[0]) > x[1]+y[1]
                for key in ("AB_sign","three_cycle","antisymmetric_probability"):
                    x = rows[f"{route}/pin/vacancy/{sub}"][key]
                    y = rows[f"{route}/vacancy/vacancy/{sub}"][key]
                    assert abs(x[0]-y[0]) <= x[1]+y[1]
        out[st] = rows
    return out


if __name__ == "__main__":
    print(json.dumps(decode(json.loads((HERE/"counts.json").read_bytes())), indent=2))
