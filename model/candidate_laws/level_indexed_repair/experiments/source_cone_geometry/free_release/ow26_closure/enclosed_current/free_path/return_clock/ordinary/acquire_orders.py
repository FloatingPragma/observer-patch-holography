"""Repeat purchases on independently settled copies in both outside orders."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire_spheres.py"))
A = LAB["A"]
buy = LAB["buy"]
preparations = run_path(str(HERE / "orders.py"))["preparations"]


def measure(base, sites, funds, pair, reverse):
    c, a, b, f, u, v, w, x, y = sites
    ready, flight = buy(base, funds, reverse)
    row = {"flight": flight}
    for label, sequence in (("rs", pair), ("sr", pair[::-1])):
        current = ready
        outside = []
        for h in sequence:
            current, receipt = buy(current, {h: 2}, reverse)
            outside.append(receipt)
        arm = {"outside": outside}
        for h in (a, b):
            arm[str(h)] = [buy(current, {h: n}, reverse)[1] for n in (1, 2)]
        arm["clock"] = buy(current, {u: 6, v: 6, f: 10, w: 2}, reverse)[1]
        row[label] = arm
    return row


def panel(key, old):
    level, seed = map(int, key.split("/"))
    mesh = A["prepare"](level, seed=seed)
    mesh.stock[:] = 0
    mesh.mask[:] = 0
    chart = {int(h): v for h, v in old["chart"].items()}
    assert all(list(mesh.near[h]) == v for h, v in chart.items())
    base = A["Settlement"](mesh).advance()
    probes = old["probes"]
    targets = {h: v[int(probes[str(h)][str(h)], 16)] for h, v in chart.items()}
    result = {}
    for sites in LAB["candidates"](chart, probes):
        name = "/".join(map(str, sites))
        result[name] = cases = {}
        for label, funds, pair in preparations(chart, targets, sites):
            cases[label] = measure(base, sites, funds, pair, False)
            assert cases[label] == measure(base, sites, funds, pair, True)
    print(key, len(result), sum(map(len, result.values())), flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions and run without arguments.")
    engine = LAB["LAB"]["LAB"]
    reference = engine["PRE"]["load"](HERE / "spheres.json.gz")
    records = {k: panel(k, v) for k, v in reference.items()}
    engine["save"](HERE / "orders.json.gz", records, bool(sys.argv[1:]))
