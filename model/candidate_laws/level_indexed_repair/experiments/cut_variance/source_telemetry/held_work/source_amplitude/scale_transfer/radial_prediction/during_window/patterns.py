"""Check intermediate source doses and what remote port comparisons identify."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "read_remote.py"))
read = lab["read"]


def expectation_certificate(histograms):
    labels = list(histograms)
    words = sorted(set().union(*(counts.keys() for counts in histograms.values())))
    amount = [Q(4 - k.bit_count()) for s, k in labels]
    rows = [
        [Q(histograms[label][w], 16) for w in words]
        + [amt]
        + [Q(i == j) for j in range(len(labels))]
        for i, (label, amt) in enumerate(zip(labels, amount, strict=True))
    ]
    pivots = []
    for col in range(len(words)):
        last = len(pivots)
        picked = next((j for j in range(last, len(rows)) if rows[j][col]), None)
        if picked is None:
            continue
        rows[last], rows[picked] = rows[picked], rows[last]
        pivot = [v / rows[last][col] for v in rows[last]]
        rows[last] = pivot
        for j, line in enumerate(rows):
            if j != last and line[col]:
                rows[j] = [v - line[col] * w for v, w in zip(line, pivot, strict=True)]
        pivots.append(col)
    for r in rows[len(pivots) :]:
        assert not any(r[: len(words)])
        if r[len(words)]:
            relation = r[len(words) + 1 :]
            assert sum(relation) == 0
            norm = sum(v for v in relation if v > 0)
            mixtures = [[max(sign * v, 0) / norm for v in relation] for sign in (1, -1)]
            assert all(sum(w) == 1 for w in mixtures)
            obs = [
                [
                    sum(
                        u * histograms[label][w]
                        for label, u in zip(labels, weights, strict=True)
                    )
                    for w in words
                ]
                for weights in mixtures
            ]
            means = [
                sum(u * a for u, a in zip(weights, amount, strict=True))
                for weights in mixtures
            ]
            assert obs[0] == obs[1] and means[0] != means[1]
            return dict(
                recoverable=False,
                means=list(map(str, means)),
                mixtures=[
                    {
                        f"{s}/{k}": str(u)
                        for (s, k), u in zip(labels, weights, strict=True)
                        if u
                    }
                    for weights in mixtures
                ],
            )
    scores = [Q(0)] * len(words)
    for i, col in enumerate(pivots):
        scores[col] = rows[i][len(words)]
    for label, amt in zip(labels, amount, strict=True):
        assert (
            sum(histograms[label][w] * v for w, v in zip(words, scores, strict=True))
            / 16
            == amt
        )
    return dict(
        recoverable=True,
        rank=len(pivots),
        scoreSpan=str(max(scores) - min(scores)),
        scores={
            ",".join(map(str, w)): str(v)
            for w, v in zip(words, scores, strict=True)
            if v
        },
    )


def check():
    suite = read["load"](HERE / "pattern-books.json.gz")
    fresh = read["load"](HERE / "fresh-remote-books.json.gz")
    calibration = json.loads((HERE / "assay.json").read_text())[
        "sourceReadingsByOpening"
    ]
    histogram = {}
    dated = {}
    detailed = {}
    paired_words = {}
    response = {}
    for seed in (1500, 1504):
        src = lab["get_source"](seed) if seed == 1500 else fresh["sources"][str(seed)]
        cold = {int(h): s for h, s in src["sites"].items()}
        (sink,) = {v for s in cold.values() for v in s["near"] if v not in cold}
        cuts = list(read["rims"](cold, sink))[:9]
        gates = {v for _, v in cuts[8][1]}
        accepted = calibration[str(seed)]["locallySelectedTurnsAt43"]
        for k in range(16):
            signed = []
            words = Counter()
            dates = Counter()
            full = Counter()
            wordlist = []
            for m in range(16):
                s, k2 = f"{seed}/{m}/{k}", f"{seed}/{m}/{k}/during"
                base = read["after_source"](
                    cold,
                    read["book"](src["modes"]["location"]["runs"][str(m)]["words"]),
                )
                e = read["book"](suite["early"][k2]["tapes"]["early"])
                phases, ports, z7, z8, tickets = lab["measure"](
                    base, e, suite["books"][s], cuts, gates
                )
                signed.append((z7, z8))
                bt = [Q(1, 2) - (m >> i & 1) for i in range(4)]
                assert z7 == sum(bt) and z8 == sum(
                    (-1 if k >> i & 1 else 1) * v for i, v in enumerate(bt)
                )
                words[phases] += 1
                wordlist.append(phases)
                stamps = {
                    t[0]: (tuple(t), tuple(at), tuple(arrival))
                    for t, at, arrival in tickets
                }
                # Absolute local credits involve no cross-observer subtraction.
                dates[
                    tuple((stamps[h][0][1], stamps[h][1][2]) for h in lab["callers"])
                ] += 1
                full[tuple(stamps[h] for h in lab["callers"])] += 1
            first, second = zip(*signed, strict=True)
            assert (
                Counter(first)
                == Counter(second)
                == Counter({0: 6, 1: 4, -1: 4, 2: 1, -2: 1})
            )
            var = sum((a + b) ** 2 for a, b in signed) / 16
            assert var == 4 - k.bit_count()
            histogram[seed, k] = words
            dated[seed, k] = dates
            detailed[seed, k] = full
            paired_words[seed, k] = wordlist
            response[f"{seed}/{k}"] = dict(
                variance=str(var),
                hitsAt43=sum(n for w, n in words.items() if w[2] in accepted),
            )
    certs = {}
    for tag, scope in (("1500", (1500,)), ("1504", (1504,)), ("both", (1500, 1504))):
        certs[tag] = {}
        for dictionary, wordbooks, axes in (
            ("turns", histogram, (2,)),
            ("turns", histogram, (1, 2, 3)),
            ("turns", histogram, (0, 1, 2, 3)),
            ("doorAndLocalCredit", dated, (2,)),
            ("doorAndLocalCredit", dated, (0, 1, 2, 3)),
            *(
                ("fullDatedTickets", detailed, axes)
                for n in range(1, 5)
                for axes in combinations(range(4), n)
            ),
        ):
            reduced = {}
            for label, words in wordbooks.items():
                if label[0] not in scope:
                    continue
                out = Counter()
                for w, cnt in words.items():
                    out[tuple(w[i] for i in axes)] += cnt
                reduced[label] = out
            same = [
                (a, b)
                for a, b in combinations(reduced, 2)
                if a[1].bit_count() != b[1].bit_count() and reduced[a] == reduced[b]
            ]
            certs[tag][
                dictionary + " " + "/".join(str(lab["callers"][i]) for i in axes)
            ] = dict(
                **expectation_certificate(reduced),
                equalPureProfiles=same[:1],
                numberOfEqualPurePairs=len(same),
                identicalPlacementTurns=(
                    sum(
                        p == q
                        for p, q in zip(
                            paired_words[same[0][0]],
                            paired_words[same[0][1]],
                            strict=True,
                        )
                    )
                    if same
                    else None
                ),
            )
    return dict(policyResponses=response, sourceAmountCertificates=certs)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(), indent=2) + "\n"
    dest = HERE / "patterns.json"
    if args.record:
        dest.write_text(raw)
    assert raw == dest.read_text()
    print(
        "32 distinct source profiles, 512 runs and observer mixture certificates verified."
    )
