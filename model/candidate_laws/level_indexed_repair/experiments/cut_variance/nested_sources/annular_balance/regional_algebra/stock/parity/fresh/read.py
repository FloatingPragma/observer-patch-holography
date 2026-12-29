"""Measure both registered entropy slopes and check the complete exterior readout."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import isclose, log
from pathlib import Path
from runpy import run_path
from struct import unpack_from

HERE = Path(__file__).resolve().parent
SEEDS = range(1510, 1526)
KEYS = tuple(f"{m}/{d}" for m in range(8) for d in (0, 3))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def signs(key):
    mask, donor = map(int, key.split("/"))
    bits = (int(donor == 3), *(int(bool(mask & (1 << i))) for i in range(3)))
    return (1 if bits[0] else -1, 1 if sum(bits) % 2 == 0 else -1), bits


def independent_slope(classes, sign):
    def entropy(t):
        value = 0.0
        for members in classes.values():
            weight = sum((1 + t * sign[k]) / 16 for k in members)
            value -= weight * log(weight)
        return value

    w = 1.0e-4
    return (entropy(w) - entropy(-w)) / (2 * w)


def check_warm(spec, meta, homes, directory):
    assert spec["rawSHA256"] == meta["sha256"] and spec["entries"] == meta["entries"]
    assert spec["homes"] == meta["homes"] == len(homes)
    assert spec["rawBytes"] == 4 * len(homes) + spec["entries"]
    if directory is None:
        return spec["credit4"]
    compressed = (directory / spec["file"]).read_bytes()
    assert (
        len(compressed) == spec["compressedBytes"]
        and sha256(compressed).hexdigest() == spec["compressedSHA256"]
    )
    raw = gzip.decompress(compressed)
    assert sha256(raw).hexdigest() == meta["sha256"]
    start = 0
    credit4 = None
    for h in sorted(homes):
        (n,) = unpack_from("<I", raw, start)
        if h == 4:
            credit4 = sum((w & 7) >= 3 for w in raw[start + 4 : start + 4 + n])
        start += 4 + n
    assert start == len(raw) and meta["homes"] == len(homes)
    assert len(raw) - 4 * len(homes) == meta["entries"]
    assert credit4 == spec["credit4"]
    return credit4


def audit_source(label, raw, sites, sink):
    # At ordinary clearance net paid work at a home exactly recovers its prior grant.
    grants = {}
    paired = Counter()
    mask, donor = map(int, label.split("/"))
    for k, tape in raw.items():
        h = int(k)
        balance = 0
        for w in bytes.fromhex(tape):
            op = w & 7
            assert op < 6
            if op < 3:
                recipient = sites[h]["near"][op]
                if recipient != sink:
                    paired[h, recipient, w >> 3] += 1
                balance += 1
            else:
                sender = sites[h]["priority"][op - 3]
                paired[sender, h, w >> 3] -= 1
                balance -= 1
        if balance:
            grants[h] = balance
    assert not any(paired.values())
    assert grants == dict.fromkeys(
        [donor, *(h for i, h in enumerate((9, 4, 6)) if mask & (1 << i))], 1
    )


def response_class(d, p):
    if d == p == 1:
        return "bothZero"
    if d == 1:
        return "parityOnly"
    if p == 1:
        return "donorOnly"
    if d == p:
        return "sameExact"
    if d == 1 / p:
        return "oppositeExact"
    return "sameSignUnequal" if (d > 1) == (p > 1) else "oppositeSignUnequal"


def analyze_region(arm, answers, sites, inside):
    classes = defaultdict(list)
    outer = {}
    reports = {}
    for key in KEYS:
        raw = arm[key]["source"]
        inner = tuple((h, raw[str(h)]) for h in sorted(inside) if str(h) in raw)
        outer[key] = tuple(
            sorted((int(h), w) for h, w in raw.items() if int(h) not in inside)
        )
        fresh = arm[key]["exterior"]
        reports[key] = tuple(
            (h, fresh[str(h)]) for h in sorted(inside) if str(h) in fresh
        )
        classes[inner].append(key)
    exact = {}
    by_class = []
    refinements = []
    missed = []
    for members in classes.values():
        d = len(set(outer[k] for k in members))
        assert d == len(members)
        width = len(set(tuple(answers[k]) for k in members))
        new = len(set(reports[k] for k in members))
        if new > 1:
            refinements.append(members)
        if width != d:
            missed.append(members)
        for k in members:
            exact[k] = d
        by_class.append(
            dict(
                members=members,
                distinctAnswersAt4=width,
                distinctFreshInteriorBooks=new,
            )
        )
    ratios = []
    for i in (0, 1):
        sign = {k: signs(k)[0][i] for k in KEYS}
        assert sum(sign.values()) == 0
        ratio = Fraction(1)
        for k in KEYS:
            ratio *= Fraction(exact[k]) ** -sign[k]
        assert isclose(
            log(ratio) / 16, independent_slope(classes, sign), abs_tol=3.0e-9
        )
        ratios.append(ratio)
    return dict(
        interiorClasses=len(classes),
        eachPreparationCompletionCount=exact,
        groupChecks=by_class,
        donorExp16=str(ratios[0]),
        parityExp16=str(ratios[1]),
        donorOpennessExp16=str(1 / ratios[0]),
        parityOpennessExp16=str(1 / ratios[1]),
        comparison=response_class(*ratios),
        missedCompletions=missed,
        refinements=refinements,
    )


def analyze(ann, warm_dir):
    manifest = json.loads((HERE / "warm-manifest.json").read_text())
    # The parity score leaves every proper marginal (any one, two or three
    # funding bits) unchanged. Check this for the actual enrolled four-bit support.
    for size in range(4):
        for chosen in combinations(range(4), size):
            for values in product((0, 1), repeat=size):
                assert (
                    sum(
                        signs(k)[0][1]
                        for k in KEYS
                        if tuple(signs(k)[1][j] for j in chosen) == values
                    )
                    == 0
                )
    cut = ann.parents[1]
    geo = load(cut / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    cuts = list(run_path(str(cut / "shared/measure.py"))["rims"](sites, geo["sink"]))
    ex = run_path(str(ann / "regional_algebra/stock/exterior/read.py"))
    fresh = load(HERE / "books.json.gz")
    assert {int(s) for s in fresh} == set(SEEDS)
    out = {}
    bycut = defaultdict(Counter)
    for seed in SEEDS:
        s = fresh[str(seed)]
        warm_credit4 = check_warm(manifest[str(seed)], s["warm"], sites, warm_dir)
        arms = s["arms"]
        assert set(arms) == set(KEYS)
        answers = {}
        marks = {}
        for k, v in arms.items():
            audit_source(k, v["source"], sites, geo["sink"])
            assert v["startCredit4"] == warm_credit4 + sum(
                (w & 7) >= 3 for w in bytes.fromhex(v["source"].get("4", ""))
            )
            words = ex["books"](v["exterior"])
            ex["check_tickets"](words, sites)
            answer, dates = ex["decode"](words, sites, v["startCredit4"])
            # Preserve any failure to recover original completions. Record the bits
            # read before comparing groups; prior settings are not decoder inputs.
            # Source tickets independently certify these admitted bits on all 256 histories.
            mask = int(k.split("/")[0])
            assert answer == (bool(mask & 2), bool(mask & 4))
            answers[k] = answer
            marks[k] = dict(answer=answer, markerCredits=dates)
        levels = {
            r: analyze_region(arms, answers, sites, cuts[r][0]) for r in (3, 4, 5)
        }
        for r, lv in levels.items():
            bycut[r][lv["comparison"]] += 1
        d = [Fraction(z["donorExp16"]) for z in levels.values()]
        p = [Fraction(z["parityExp16"]) for z in levels.values()]
        if d == p:
            relation = "bothZero" if all(v == 1 for v in p) else "sameExact"
        elif all(a * b == 1 for a, b in zip(d, p, strict=True)):
            relation = "oppositeExact"
        elif all(v == 1 for v in d):
            relation = "parityOnly"
        elif all(v == 1 for v in p):
            relation = "donorOnly"
        else:
            relation = "otherBothNonzero"
        out[seed] = dict(
            cuts=levels, exteriorMeter=marks, originalVectorRelation=relation
        )
    return dict(
        openings=out,
        byCutClassifications=bycut,
        parityNonzeroOpenings=[
            s
            for s, v in out.items()
            if any(c["parityExp16"] != "1" for c in v["cuts"].values())
        ],
        vectorClasses=Counter(v["originalVectorRelation"] for v in out.values()),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--area", type=Path)
    cli.add_argument(
        "--warm-dir",
        type=Path,
        help="Directory of warm tapes to authenticate and inspect",
    )
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    values = analyze(ann.resolve(), o.warm_dir)
    raw = json.dumps(values, sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if o.record:
        path.write_text(raw)
    assert path.read_text() == raw
    for seed, v in values["openings"].items():
        print(
            seed,
            [(z["donorExp16"], z["parityExp16"]) for z in v["cuts"].values()],
            v["originalVectorRelation"],
        )
    print(values["vectorClasses"])
