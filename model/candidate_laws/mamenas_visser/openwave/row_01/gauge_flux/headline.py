"""Read the original-start observer ledgers without NumPy, SciPy or a model checkout."""
import gzip
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
TESTS = 131072
ALPHA = 0.01
WIRES = ("primary", "rechart", "reversed_flux")
CHARGES = ("0", "0.5", "1", "-1", "2")


def interval(count, total):
    radius = math.sqrt(math.log(2*TESTS/ALPHA)/(2*total))
    return [max(0.0, count/total-radius), min(1.0, count/total+radius)]


def check_count(count, total, p):
    lo, hi = interval(count, total)
    assert lo - 1e-12 <= p <= hi + 1e-12, (count, total, p, lo, hi)


def difference(one, other, n):
    lo1, hi1 = interval(one, n)
    lo2, hi2 = interval(other, n)
    return [lo1-hi2, hi1-lo2]


def decode(raw):
    native_starts, shots = raw["route_starts"], raw["flux_starts"]
    assert raw["source"] == [12,4029,3] and native_starts == 2**40 and shots == 2**19
    assert len(raw["faces"]) == 5 and len({tuple(face) for face in raw["faces"]}) == 5
    labs = []
    for lab in raw["labs"]:
        native = {}
        assert len(lab["native"]) == 25
        for key, (failure, positive, negative) in lab["native"].items():
            survived = native_starts
            for row in failure:
                # Validate each first-failure reason and the next-stage acceptance.
                assert len(row) == 3
                for n in row + [survived-sum(row)]:
                    check_count(n, survived, 0.25)
                survived -= sum(row)
            assert survived == positive+negative
            if key.startswith("same/"):
                assert negative == 0
            native[key] = {"both_returned": survived, "negative": negative,
                           "negative_interval": interval(negative, survived)}
        assert len(lab["rail"]) == 51 and len(lab["matter"]) == 510
        for wire in WIRES:
            for k in range(17):
                theta = (-1 if wire == "reversed_flux" else 1)*k*math.pi/4
                key = f"{wire}/{k}"
                for n, quadrature in zip(lab["rail"][key], (math.cos(theta), math.sin(theta)), strict=True):
                    check_count(n, shots, (1+quadrature)/2)
                for charge in CHARGES:
                    fringe = math.cos(float(charge)*theta)
                    for mode in ("sharp", "delayed"):
                        bins = lab["matter"][f"{key}/{charge}/{mode}"]
                        assert len(bins) == 6 and sum(bins) == shots
                        c = fringe if mode == "delayed" else 0.0
                        theory = [0.5,0.125,5/32-c/8,5/64+c/16,1/16,5/64+c/16]
                        for n, p in zip(bins, theory, strict=True):
                            check_count(n, shots, p)
        contrast = {}
        for charge in CHARGES:
            contrast[charge] = {}
            for mode in ("sharp", "delayed"):
                row = lambda k: lab["matter"][f"primary/{k}/{charge}/{mode}"][3]
                contrast[charge][mode] = {
                    "zero_minus_pi": difference(row(0),row(4),shots),
                    "zero_minus_2pi": difference(row(0),row(8),shots),
                }
        labs.append({"lab_seed":lab["lab_seed"], "routes":native, "returns_by_character":contrast})
    return {"source":raw["source"], "outward_faces":raw["faces"], "route_starts_per_lab_arm":native_starts,
            "flux_starts_per_lab_setting":shots, "two_lab_confidence_at_least":1-ALPHA,
            "both_labs":labs}


def main():
    raw = json.loads(gzip.decompress((HERE / "counts.json.gz").read_bytes()))
    summary = decode(raw)
    assert json.loads((HERE / "results.json").read_text()) == summary
    for lab in summary["both_labs"]:
        results = lab["routes"]
        for group in ("backtrack/", "exchange/", "same/"):
            rows = [r for name,r in results.items() if name.startswith(group)]
            print(lab["lab_seed"], group.rstrip("/"), "positive lower limits",
                  sum(r["negative_interval"][0] > 0 for r in rows), "/", len(rows),
                  "negative signs", sum(r["negative"] for r in rows))
        for charge in ("1", "0.5"):
            print(lab["lab_seed"], "q", charge, lab["returns_by_character"][charge])
    print("All registered count intervals contain the sharp-null, delayed-fringe and reference predictions.")


if __name__ == "__main__":
    main()
