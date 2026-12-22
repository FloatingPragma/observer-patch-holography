"""Open the sealed forecasts, check every report and score all predictions."""
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

from flint import ctx
import numpy as np
from scipy.stats import binom

from model.candidate_laws.duet.experiments.duet_cycle.face import forecast, recover
from .bounds import accepted, exact_returns
from .design import DEN, DRAWS, PAID, STOPS, TRIALS, check
from .native import encode, histogram, public
from .reader import infer, neutral_check, predictions
from .separate import archived, prices


def steps(data):
    it = iter(bytes.fromhex(data))
    count = 0
    for mask in it:
        check(mask <= 3, "invalid wait")
        if mask == 3:
            check(next(it) == 1, "failed transfer")
            count += 1
    return count


def verify_survey(folder, index, rows):
    seen = set()
    for (h,n), row in zip(product(range(5), STOPS), rows, strict=True):
        check((row["home"], row["stop"]) == (h,n), "duplicate or missing setting")
        raw = (folder/f"neutral-{index}-{h}-{n}").read_bytes()
        summary = histogram(raw, DRAWS[STOPS.index(n)])
        check(summary["counts"] == row["counts"] and summary["digest"] == row["digest"]
              and row["digest"] not in seen, "stream mismatch")
        seen.add(row["digest"])


def verify_confirmations(record):
    masks = []
    for value in record["ready"]:
        raw = bytes.fromhex(value)
        masks.append(histogram(raw, TRIALS))
        check(max(raw) < 32, "invalid mask")
        masks[-1]["counts"] = masks[-1]["counts"][:32]
    ready = forecast.ready_counts(record["ready"]).tolist()
    paid = []
    for (h,n), (delivery, results, refunds) in zip(
            product(range(5,20), PAID), record["paid"], strict=True):
        raw = bytes.fromhex(results)
        dist = recover.distances(h)
        count = steps(refunds)
        check(steps(delivery) == dist[5] and count == sum(dist[v % 20] for v in raw),
              "transfer distance")
        paid.append(dict(home=h, stop=n, refund_hops=count, **histogram(raw, TRIALS)))
    hits = [row["counts"][row["home"]] for row in paid]
    check(hits == forecast.count_paid(record["paid"]).ravel().tolist(), "paid ordering")
    return dict(face_masks=masks, ready=ready, paid=paid, hits=hits)


def misses(counts, probabilities, labels):
    return [label for label,k,p in zip(labels, counts, probabilities, strict=True)
            if accepted(k, TRIALS, p) is not True]


def score(candidate, data):
    profile = candidate["prices"]
    ready, paid, control = predictions(profile)
    if paid is None:
        return dict(failure="promised spare unavailable")
    for name, vector in zip(("ready", "paid", "control"), (ready, paid, control)):
        check(list(map(float, vector)) == candidate[name], "altered forecast")
    k = np.array(data["hits"])
    p, q = (np.array(candidate[key]) for key in ("paid", "control"))
    residual = np.array(profile, float)
    residual[5] -= 1
    np.testing.assert_allclose(forecast.paid(residual).ravel(), p, atol=1e-11, rtol=0)
    residual[5:] = residual[5:].mean()
    np.testing.assert_allclose(forecast.paid(residual).ravel(), q, atol=1e-11, rtol=0)
    ll = binom.logpmf(k, TRIALS, p).sum()
    baseline = binom.logpmf(k, TRIALS, q).sum()
    labels = list(product(range(5,20), PAID))
    return dict(ready_misses=misses(data["ready"], ready, range(20)),
                paid_misses=misses(k.tolist(), paid, labels),
                control_misses=misses(k.tolist(), control, labels),
                log_likelihood=float(ll), control_log_likelihood=float(baseline),
                gain=float(ll-baseline))


def summarize(folder):
    sealed = (folder/"sealed.json").read_bytes()
    predictions_by_run = json.loads(sealed)
    runs = []
    for i, (ref, reading) in enumerate(zip(archived(), predictions_by_run, strict=True)):
        rows = json.loads((folder/f"survey-{i}.json").read_bytes())
        verify_survey(folder, i, rows)
        table = public(rows)
        check(infer(table) == reading, "sealed reader mismatch")
        raw = (folder/f"opening-{i}.json").read_bytes()
        opening = json.loads(raw)
        check(opening == {k:ref[k] for k in ("edges","contacts","moves")}, "opening mismatch")
        for a,b,bills in opening["moves"]:
            check(steps(bills) == recover.distances(a)[b], "opening transfers")
        truth = prices(opening)
        with ctx.workprec(256):
            flags = neutral_check(truth, table["counts"])
            neutral = exact_returns(truth)
            probs = np.array([[float(z) for z in row[:5]] for row in neutral])
            hits = np.array(table["counts"]).T
            n = np.array(DRAWS)[:,None]
            tail = np.minimum(binom.cdf(hits,n,probs),binom.sf(hits-1,n,probs))
            packet = gzip.decompress((folder/f"confirmation-{i}.gz").read_bytes())
            data = verify_confirmations(json.loads(packet))
            scores = [score(c, data) for c in reading["compatible"]]
        primary = (not flags and not reading["unresolved"] and len(scores) == 1
                   and reading["compatible"][0]["prices"] == truth)
        runs.append(dict(opening_sha256=sha256(raw).hexdigest(),
                         confirmation_sha256=sha256(packet).hexdigest(),
                         truth=truth, neutral_flags=flags, min_neutral_tail=float(tail.min()),
                         primary=primary, survey=rows, confirmations=data, scores=scores,
                         full_agreement=primary and "failure" not in scores[0]
                         and not scores[0]["ready_misses"] and not scores[0]["paid_misses"]))
    neutral_draws = sum(sum(r["counts"]) for run in runs for r in run["survey"])
    exchanges = sum(r["stop"]*sum(r["counts"]) for run in runs for r in run["survey"])
    collections = sum(sum(r["counts"]) for run in runs for r in run["confirmations"]["paid"])
    check(len(runs) == 3 and neutral_draws == 80609280 and exchanges == 505282560
          and collections == 69120 and DEN == 57000, "budget")
    return dict(sealed_sha256=sha256(sealed).hexdigest(), neutral_draws=neutral_draws,
                neutral_exchanges=exchanges, paid_collections=collections,
                paid_exchanges=45*TRIALS*sum(PAID), ready_questions=36*TRIALS, runs=runs)


if __name__ == "__main__":
    print(json.dumps(summarize(Path(sys.argv[1])), indent=2))
