"""Read only 110's sign, then compare the fixed probability laws."""

from io import BytesIO
import json
from math import fsum, log, log1p, sqrt
from zipfile import ZipFile

import numpy as np
from scipy.stats import binomtest, fisher_exact

from . import phase_run as run, predict
from .read import check


def outcomes(view):
    book = json.loads((view / "manifest.json").read_bytes())
    check(list(book["cases"]) == list(run.BOOK), "settings")
    for name, value in json.loads(json.dumps(run.pin())).items():
        if name != "numpy":
            check(book[name] == value, "preparation")
    check(
        len({t["common"] for t in book["cases"].values()}) == 1, "different background"
    )
    with ZipFile(view / "recordings.zip") as z:
        check(z.namelist() == [k + ".npz" for k in run.BOOK], "incomplete series")
        for k, (a, i) in run.BOOK.items():
            case = book["cases"][k]
            raw = z.read(k + ".npz")
            check(
                run.s.sha256(raw).hexdigest() == case["file"]
                and case["setting"] == [a, i],
                "case",
            )
            check(
                [s["receiver"] for s in case["seals"]] == run.RECEIVERS
                and len({s["active_sha256"] for s in case["seals"]}) == 1,
                "seals",
            )
            with np.load(BytesIO(raw)) as f:
                y = int(f["hand"][3, 110])
                u, v = f["offers"]
            check(
                y in (-1, 1)
                and abs((u - v) / sqrt(12) - run.FORECASTS[a]["phase"]) < 1e-12,
                "wrong comparison",
            )
            if not i:
                baseline = (u + v) / 2
            check(abs((u + v) / 2 - baseline) < 1e-12, "offer sum")
            yield a, y


def bern(k, n, p):
    return (k * log(p) if k else 0) + ((n - k) * log1p(-p) if k < n else 0)


def report(view=run.VIEW):
    rebuilt = predict.prediction()
    for row, old in zip(rebuilt, run.FORECASTS, strict=True):
        for k, v in row.items():
            check(abs(old[k] - v) < 1e-12, "different forecast")
    y = list(outcomes(view))
    table = []
    for i, row in enumerate(run.FORECASTS):
        signs = [s for j, s in y if i == j]
        n = len(signs)
        k = signs.count(1)
        check(n == 128, "missing signs")
        test = binomtest(k, n, row["probability"])
        table.append(
            dict(
                **row,
                yes=k,
                n=n,
                rate=k / n,
                ci95=list(test.proportion_ci()),
                probability_test=test.pvalue,
            )
        )

    def best(rows):
        n = sum(t["n"] for t in rows)
        k = sum(t["yes"] for t in rows)
        return bern(k, n, k / n)

    def likelihood(key):
        return fsum(bern(t["yes"], t["n"], t[key]) for t in table)

    ll = likelihood("probability")
    log_e = dict(
        common=ll - best(table),
        direction=ll
        - sum(best([t for t in table if (t["phase"] > 0) == p]) for p in (True, False)),
        dephased=ll - likelihood("dephased"),
    )
    reverse = fisher_exact([[t["yes"], t["n"] - t["yes"]] for t in table[:2]]).pvalue
    return dict(
        n=len(y),
        writes=len(y) * 21,
        log_e=log_e,
        threshold=log(60),
        passes={k: v > log(60) for k, v in log_e.items()},
        failures=[i for i, r in enumerate(table) if r["probability_test"] < 0.005],
        original_pair_two_sided=float(reverse),
        table=table,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
