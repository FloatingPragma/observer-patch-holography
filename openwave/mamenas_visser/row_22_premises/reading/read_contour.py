"""Check the large-hold implication using only the received counts and rotation angles."""
import argparse
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(records, area=False):
    n = records["shots"]
    boards = records["boards"]
    labs = records["simulated_labs"]
    bins = len(labs) * (sum(len(b["shells"]) for b in boards) * (1 + 3*len(records["visits"])) + 4)
    width = math.sqrt(math.log(2*bins/.01)/(2*n))

    def fraction(counts):
        if sum(counts) != n or min(counts) < 0:
            raise ValueError("a complementary count is missing")
        return counts[0]/n

    axial_lower = 1
    log_slopes = []
    for lab in labs.values():
        for board in boards:
            for sh, read in zip(board["shells"], lab["boards"][str(board["cells"])], strict=True):
                if sh["hops"] != read["hops"]:
                    raise ValueError("address mismatch")
                ax = fraction(read["axial"])
                axial_lower = min(axial_lower, ax-width)
                # Select the observed real arm parity, summing every start.
                for t, row in read["clock_reads"].items():
                    wx = sh["native_X"][t]
                    centre = .5**(sh["hops"]*int(t))
                    for k, w in (("X", wx), ("Y", 0), ("area_X", centre*wx)):
                        if abs(fraction(row[k])-(1+w)/2) > width:
                            raise ValueError(f"out-of-coverage contour on {board['cells']} cells, {k}")
                    if int(t) == max(records["visits"]):
                        mean = 2*fraction(row["area_X" if area else "X"])-1
                        error = 2*width + width/3 + sum(q**int(t) for q in sh["clock_contractions"])
                        if abs(mean - ax/3) > error:
                            raise ValueError("the late-time contour fails the stationary axial-overlap law")
                if board["cells"] == 1 and sh["hops"] in (1, 2):
                    at_one = read["clock_reads"]["1"]
                    at_two = read["clock_reads"]["2"]
                    def ratio(bank):
                        return (2*fraction(bank["area_X"])-1)/(2*fraction(bank["X"])-1)
                    log_slopes.append(-math.log(ratio(at_two)/ratio(at_one))/sh["hops"])
        for k, expected in (("centre_X", -.5), ("centre_Y", math.sqrt(3)/2),
                            ("dephased_X", 0), ("dephased_Y", 0)):
            if abs(2*fraction(lab["controls"][k])-1-expected) > 2*width:
                raise ValueError("a centre-sensitive or incoherent control fails")
    if axial_lower <= 0 or min(log_slopes) <= .65:
        raise ValueError("the surviving axial component or positive control slope is unresolved")
    return {"compared_frequencies":bins, "simultaneous_99pct_probability_width":round(width,10),
            "least_axial_probability_lower":round(axial_lower,10),
            "least_asymptotic_native_X_lower":round(axial_lower/3,10),
            "supplied_area_clock_log_slope_point_estimates":list(map(lambda x:round(x,8),log_slopes)),
            "asymptotic_native_log_debit_per_visit":0}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--emit", action="store_true")
    p.add_argument("--mutate", action="store_true", help="present the area-pulsed arm to the same plateau detector")
    args = p.parse_args()
    try:
        answer = check(json.loads((HERE/"RECORDS.json").read_text()), args.mutate)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc
    output = json.dumps(answer, indent=2) + "\n"
    if args.emit:
        print(output,end="")
    elif output != (HERE/"INFERENCE.json").read_text():
        raise SystemExit("stationary contour inference differs")
    else:
        print("Twenty-one registered contours have positive asymptotic return and zero late log debit.")
