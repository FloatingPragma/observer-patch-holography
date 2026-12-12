"""Two products of one strict conversion, timed on the same release aperture."""

import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
import subprocess

import numpy as np
from sympy import I, Matrix, Rational as Q, eye, kronecker_product, zeros

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
RECEIPT = HERE / "readings.json"
SMALL = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
LARGE = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
LOAD = (0, 1, 1, 1, 1, 1, 2)
EMPTY, UPPER, LOWER, DOUBLE = 0, 4, 5, 6


def check(ok, message):
    if not ok:
        raise ValueError(message)


def small_track():
    manifest = (RUNS / "manifest.json").read_bytes()
    check(sha256(manifest).hexdigest() == SMALL, "Complete-sphere manifest")
    run, = [r for r in json.loads(manifest)["runs"] if r["level"] == 1 and r["seed"] == 2026120113]
    file = RUNS / run["archive"]
    check(sha256(file.read_bytes()).hexdigest() == run["archive_sha256"], "Level 1 archive")
    rim, balance = [1, 18, 28, 66, 25], [3, 0, 4, 7]
    rows = []
    with np.load(file, allow_pickle=False) as data:
        for i in rim + balance:
            r, e = data["primary_rows"][i], data["electric"][i]
            rows.append(dict(id=i, peers=data["neighbors"][i].tolist(), ports=data["mouths"][i].tolist(),
                             ranks=r[8:14].view("<u2").tolist(), words=r[4:7].tolist(),
                             electric=e[:3].tolist(), charges=e[5:7].tolist()))
    return dict(rows=rows, rim=rim, balance=balance)


def survey(track):
    rim, line = track["rim"], track["balance"]
    data = {r["id"]: r for r in track["rows"]}
    check(len(data) == len(rim) + len(line), "Sites must be disjoint")
    edges = list(pairwise([*rim, rim[0]])) + list(pairwise([rim[0], *line]))
    receipts = []
    for a, b in edges:
        x, y = data[a], data[b]
        i, j = x["peers"].index(b), y["peers"].index(a)
        rank = x["ranks"][i]
        w, v = x["words"][i], y["words"][j]
        check(rank and rank == y["ranks"][j], "Both endpoints must enroll")
        check((w >> 4) == (v >> 4) and (w & 3) == ((v >> 2) & 3)
              and (v & 3) == ((w >> 2) & 3), "Reciprocal load readings")
        check(x["electric"][i] == -y["electric"][j], "Reciprocal flux readings")
        receipts.append(dict(edge=[a, b], slots=[i, j], ports=[x["ports"][i], y["ports"][j]], rank=rank,
                             loads_and_guard=[w, v], outward_thirds=x["electric"][i]))
    check(receipts[len(rim)]["loads_and_guard"] == [18, 24], "Expected strict source")
    if rim[0] == 1569405423:
        check((receipts[len(rim)]["rank"], receipts[0]["rank"], receipts[0]["loads_and_guard"])
              == (8, 30, [1, 4]), "Archived Level 202 source and quiet comparison")
    return edges, receipts


def words(track, native, flux):
    """Obtain each word by applying actual signed Collider columns, including their flux."""
    edges, _ = survey(track)
    rim, line = track["rim"], track["balance"]
    size = len(rim)
    source = rim[0]
    stocks = dict(zip(rim + line, [DOUBLE] + [EMPTY] * size + [1, 2, 3], strict=True))
    charge = native["charges"]
    init = (stocks, [flux] * size + [-3, -3, -2, -1])

    def audit(word):
        labels, fields = word
        cuts = Counter()
        for (a, b), f in zip(edges, fields, strict=True):
            cuts[a] += f
            cuts[b] -= f
        check(all(cuts[x] == charge[label] for x, label in labels.items()), "Closed cut disagrees")

    def act(word, k, op="exchange", branch=0):
        labels, fields = word
        a, b = edges[k]
        column = native["kernelTerms"][op][f"{labels[a]},{labels[b]}"]
        check(len(column) == 1 or op == "repair" and k == size, "Unexpected branch")
        term = column[branch]
        out = labels.copy(), fields.copy()
        out[0][a], out[0][b] = term["left"], term["right"]
        out[1][k] += term["changeThirds"]
        audit(out)
        return out, term

    def generator(basis):
        n = len(basis)
        h = zeros(n)
        for j, word in enumerate(basis):
            labels, fields = word
            h[j, j] += Q(sum(f*f for f in fields), 36)
            h[j, j] += 8 * sum((LOAD[labels[a]] - LOAD[labels[b]])**2 for a, b in edges[:size])
            for k in range(n - 1):
                other, t = act(word, k)
                h[j, j] += Q(1, 2)
                h[basis.index(other), j] -= Q(t["amplitudeHalves"], 4)
        check(h == h.T, "Dressed generator is not symmetric")
        return h - h[0, 0] * eye(n)

    audit(init)
    withheld, _ = act(init, size, "withhold")
    sham, _ = act(withheld, 0)
    full = lambda w: [LOAD[w[0][rim[1]]], charge[w[0][rim[1]]]]
    check(full(sham) == [2, -3], "Withheld birth must transfer a double")
    branches, results = [], {}
    for i in range(4):
        birth, t = act(init, size, "repair", i)
        check(abs(t["amplitudeHalves"]) == 1 and {t["left"], t["right"]} == {UPPER, LOWER},
              "Incorrect strict term")
        quiet, _ = act(birth, 0, "repair")
        check(quiet == birth, "Ordinary continuation moved a product")
        first, _ = act(birth, 0)
        second, _ = act(first, 1)
        tag = birth[0][source]
        check(full(first) == [1, charge[tag]], "Missing occupied arrival")
        branches.append(dict(term=t, quiet_receiver=full(quiet), exchange_receiver=full(first),
                             rim_thirds=[w[1][:2] for w in (birth, first, second)]))
        gains = generator([birth, first]), generator([birth, first, second])
        check(results.setdefault(tag, gains) == gains, "Dependence on the private coin")
    return results, dict(branches=branches, withheld_exchange_receiver=full(sham))


@cache
def density(n, entries, timer):
    """Exact exponential average of the launched density in the complete joint-word basis."""
    h = Matrix(n, n, entries)
    c = kronecker_product(h, eye(n)) - kronecker_product(eye(n), h.T)
    result = (eye(n*n) + I * timer * c).inv()[:, 0].reshape(n, n)
    check(result == result.H and result.trace() == 1, "Invalid density")
    check(all(0 <= p <= 1 for p in result.diagonal()), "Unphysical address probabilities")
    return result


def averaged(h, timer=1):
    return density(h.rows, tuple(h), timer)


def infer(p, x, y):
    check(0 < p <= 1 and y != 0, "Ambiguous kinetic response")
    return 2*p/y, x/y


def path(j, d, gain_factor=1):
    # A held, third address adds a second occupied bond and another electric increment.
    return Matrix([[0, -j/2, 0], [-j/2, d + gain_factor*j/2, -gain_factor*j/2],
                   [0, -gain_factor*j/2, 2*d + (gain_factor-1)*j/2]])


def panel(generators, changed):
    h, extension = generators
    # Replace every charged-vacant odd-projector rate, keeping the load and field terms.
    if changed:
        adjustment = Q(1, 16) - 1
        h = h + Matrix([[0, -adjustment/2], [-adjustment/2, 0]])
        extension = extension + path(adjustment, 0)
    delta = h[1, 1]
    r = averaged(h)
    p, x, y = r[1, 1], 2*r[1, 0].as_real_imag()[0], 2*r[1, 0].as_real_imag()[1]
    check(abs(x) <= 1 and abs(y) <= 1, "Impossible signed reading")
    j, d = infer(p, x, y)
    check(d == delta and j == -2*h[0, 1], "Failed inversion")
    forecast = path(j, d)
    held = {}
    for mean in (1, 2):
        predicted = list(averaged(forecast, mean).diagonal())
        observed = list(averaged(extension, mean).diagonal())
        check(predicted == observed, "Third address contradicts two-address calibration")
        fault = list(averaged(path(j, d, Q(1, 2)), mean).diagonal())
        check(fault != observed, "Detector missed the faulty extension")
        held[str(mean)] = dict(arrivals=observed, second_contact_half_gain=fault)
    return dict(arrival=p, real_plus=(1+x)/2, imaginary_plus=(1+y)/2,
                inferred_gain=j, inferred_bias=d, held=held)


def report():
    source = json.loads(subprocess.check_output(["node", HERE / "source.mjs"]))
    check(source["charges"] == [0, 1, 1, 1, 0, -3, -3], "Charge calibration")
    tracks, all_results = {}, []
    for level, track, digest, seed in [(1, small_track(), SMALL, 2026120113), (202, source, LARGE, 2026120202)]:
        _, receipts = survey(track)
        generators = {}
        for f in (0, -3, 3, -60, 60):
            g, columns = words(track, source, f)
            if f == 0:
                tracks[str(level)] = dict(manifest_sha256=digest, seed=seed, receipts=receipts, **columns)
            generators[f] = g
        all_results.append(generators)
    check(all_results[0] == all_results[1], "The two reductions differ")
    panels = {}
    for f, g in all_results[1].items():
        neutral = panel(g[UPPER], False)
        normal = panel(g[LOWER], False)
        slow = panel(g[LOWER], True)
        ratio = normal["inferred_gain"]/neutral["inferred_gain"]
        altered = slow["inferred_gain"]/neutral["inferred_gain"]
        check(ratio == 1 and altered == Q(1, 16), "Changed interaction did not separate")
        panels[str(f)] = dict(upper=neutral, lower=normal, slow_lower=slow,
                              inverse_rate_ratio=ratio, changed_ratio=altered)
    return dict(release="20261203-electric-seams-v1", camera_sha256=source["camera_sha256"],
                tracks=tracks, by_initial_thirds=panels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    opts = parser.parse_args()
    text = json.dumps(report(), indent=2, default=str) + "\n"
    if opts.write:
        RECEIPT.write_text(text)
    else:
        check(RECEIPT.read_text() == text, "Receipt differs")
        print("Verified both tracks, both products, five field settings and all held comparisons.")
