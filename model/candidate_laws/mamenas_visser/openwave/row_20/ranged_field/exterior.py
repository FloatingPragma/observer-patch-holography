"""Retrospective cross-board comparison without changing either acquisition."""
import argparse
import gzip
import json
from pathlib import Path

from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent


def measure():
    boards = json.loads(gzip.decompress((HERE/"records.json.gz").read_bytes()))["boards"]
    training = boards["80"]["labs"][0]["angular_field"]["bins"]
    names = sorted(training["2"]["model_means"])
    out = {}
    for shape in names:
        x1,x2 = [training[k]["model_means"][shape] for k in ("2","4")]
        summaries = []
        for lab in boards["320"]["labs"]:
            row = {}
            for band, event in lab["angular_field"]["bins"].items():
                t = (event["model_means"][shape]-x2)/(x1-x2)
                forecasts = [t*a+(1-t)*b for a in training["2"]["clock_99"] for b in training["4"]["clock_99"]]
                low = event["clock_99"][0]-max(forecasts)
                high = event["clock_99"][1]-min(forecasts)
                row[band] = {"residual":[low,high],"compatible":low<=0<=high}
            summaries.append(row)
        matrix, bounds = [], []
        for size in ("80","320"):
            for lab in boards[size]["labs"]:
                for band in ("2","3","4","5","6"):
                    row = lab["angular_field"]["bins"][band]
                    x = row["model_means"][shape]
                    low,high = row["clock_99"]
                    matrix.extend([[x,1],[-x,-1]])
                    bounds.extend([high,-low])
        extrema = [linprog([v,0],A_ub=matrix,b_ub=bounds,bounds=[(None,None)]*2,method="highs")
                   for v in (1,-1)]
        if any(e.success!=extrema[0].success for e in extrema):
            raise ArithmeticError("unexpected unbounded common gain")
        out[shape] = {"other_board_no_refit":summaries,"common_gain_range_two_sizes_two_labs":
                      [float(e.x[0]) for e in extrema] if extrema[0].success else None}
    return {"status":"Retrospective exterior diagnostic after primary held bands were read.",
            "train":"80-cell first lab, bands 2 and 4","test":"all six 320-cell bands in both labs",
            "pooled_feasibility":"all bands 2 through 6 on 80 and 320 in both labs","shapes":out}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    args=parser.add_mutually_exclusive_group(required=True)
    args.add_argument("--write",action="store_true")
    args.add_argument("--check",action="store_true")
    options=parser.parse_args()
    path=HERE/"exterior.json"
    data=measure()
    if options.write:
        path.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
    elif json.loads(path.read_bytes())!=data:
        raise SystemExit("cross-board diagnostic differs")
    print("Independent-board forecasts and the four-panel common-gain feasibility test agree.")


if __name__=="__main__":
    main()
