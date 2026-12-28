"""Re-read the during-window probe tickets through local, origin-independent readers."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
LAB = HERE.parent
pattern_reader = run_path(str(LAB / "patterns.py"))
lab = pattern_reader["lab"]
read = lab["read"]
callers = (13, 41)


def events(state, tape):
    # Verify every issued and received payload. Build a local order from each journal.
    rows, _, _, issued, got, _, _ = read["incidence"](state, tape)
    homes = defaultdict(list)
    for row in rows:
        homes[row[0]].append(row)
    return homes, {t[0]: (rows[i], rows[got[t]]) for t, i in issued.items() if t in got}


def collect():
    suite = read["load"](LAB / "pattern-books.json.gz")
    fresh = read["load"](LAB / "fresh-remote-books.json.gz")
    archive = {}
    for seed in (1500, 1504):
        src = lab["get_source"](seed) if seed == 1500 else fresh["sources"][str(seed)]
        cold = {int(h): s for h, s in src["sites"].items()}
        (sink,) = {v for s in cold.values() for v in s["near"] if v not in cold}
        cuts = list(read["rims"](cold, sink))[:9]
        gates = {v for _, v in cuts[8][1]}
        for m in range(16):
            first = read["book"](src["modes"]["location"]["runs"][str(m)]["words"])
            before, _ = events(cold, first)
            base = read["after_source"](cold, first)
            for k in range(16):
                key = f"{seed}/{m}/{k}"
                early = read["book"](suite["early"][key + "/during"]["tapes"]["early"])
                during, _ = events(base, early)
                middle = read["after_source"](base, early)
                raw = suite["books"][key]
                probe, spans = events(middle, read["book"](raw["probes"]))
                _, _, a, b, check = lab["measure"](base, early, raw, cuts, gates)
                trials = {}
                for h in callers:
                    issue, receipt = spans[h]
                    history = []
                    for row in (issue, receipt):
                        u = row[0]
                        history.append(
                            before[u]
                            + during[u]
                            + [q for q in probe[u] if q[1] < row[1]]
                        )
                    assert [list(issue[4]), list(issue[:3]), list(receipt[:3])] in check
                    assert issue[4:] == receipt[4:]
                    trials[h] = (issue, receipt, *history)
                archive[seed, k, m] = (a + b, trials)
    return archive


def prior_shared(t):
    issue, _, caller_book, recipient_book = t
    source = {row[4]: row for row in caller_book if row[3] < 3}
    receive = {row[4]: row for row in recipient_book if row[3] >= 3}
    keys = source.keys() & receive.keys()
    assert keys, "Earlier shared contact must be present at both endpoints"
    key = max(keys, key=lambda k: source[k][1])
    assert key[:2] == issue[4][:2]
    assert source[key][5] == receive[key][5]
    assert key[2] + 1 == issue[4][2]
    return source[key], receive[key]


def observations(trial):
    issue, receipt, _, history = trial
    previous_issue, previous_receipt = prior_shared(trial)
    assert history and history[-1][1] + 1 == receipt[1]
    assert previous_issue[5] == previous_receipt[5]
    local = [e for e in history if e[1] > previous_receipt[1]] + [receipt]
    ports = tuple(sum(e[3] == i for e in local) for i in (3, 4, 5))
    assert len(local) == receipt[1] - previous_receipt[1]
    credit = receipt[2] - previous_receipt[2]
    assert sum(ports) == credit
    return {
        "ticketAndPayload": (*issue[4], issue[5]),
        "bothCreditIntervals": (issue[3], issue[2] - previous_issue[2], credit),
        "previousEntryOnly": (history[-1][3],),
        "doorAndPreviousEntry": (issue[3], history[-1][3]),
        "doorAndReceiptCountsBySlot": (issue[3], *ports),
    }


def split_calibration(hist):
    """Select independent calibration rows from detector counts alone; hold all other rows out."""
    words = sorted(set().union(*hist.values()))
    basis = {}
    train = {}
    for label, counts in sorted(hist.items()):
        row = [Q(counts[w]) for w in words]
        for pivot, vector in sorted(basis.items()):
            if row[pivot]:
                row = [v - row[pivot] * z for v, z in zip(row, vector, strict=True)]
        pivot = next((i for i, v in enumerate(row) if v), None)
        if pivot is not None:
            basis[pivot] = [v / row[pivot] for v in row]
            train[label] = counts
    return train


def held_readings(hist, scores, held, dose):
    result = {}
    for label in sorted(held):
        value = (
            sum(
                n * Q(scores.get(",".join(map(str, w)), "0"))
                for w, n in hist[label].items()
            )
            / 16
        )
        assert value == dose[label]
        result["%d/%d" % label] = str(value)
    return result


def audit(archive):
    all_hist = defaultdict(lambda: defaultdict(Counter))
    observed = defaultdict(list)
    for (seed, policy, placement), (source, trial) in archive.items():
        pair = [observations(trial[h]) for h in callers]
        for name in pair[0]:
            word = pair[0][name] + pair[1][name]
            all_hist[name][seed, policy][word] += 1
        observed[seed, policy].append(source)
    dose = {}
    for label, values in observed.items():
        assert len(values) == 16 and not sum(values)
        dose[label] = sum(z * z for z in values) / 16
        assert dose[label] == 4 - label[1].bit_count()

    results = {}
    for name, hist in all_hist.items():
        positive = name in ("doorAndPreviousEntry", "doorAndReceiptCountsBySlot")
        train = split_calibration(hist) if positive else hist
        cert = pattern_reader["expectation_certificate"](train)
        assert cert["recoverable"] == positive
        if positive:
            cert["withheldSourceReadings"] = held_readings(
                hist, cert["scores"], hist.keys() - train.keys(), dose
            )
            assert cert["withheldSourceReadings"]
        results[name] = cert

    comparisons = {}
    # Keep the two timing-indistinguishable populations fixed; reveal only local traffic.
    for name in (
        "bothCreditIntervals",
        "doorAndPreviousEntry",
        "doorAndReceiptCountsBySlot",
    ):
        hist = all_hist[name]
        outcomes = sorted(set().union(*hist.values()))
        probabilities = []
        for mixture in results["bothCreditIntervals"]["mixtures"]:
            weights = {
                tuple(map(int, label.split("/"))): Q(v) for label, v in mixture.items()
            }
            probabilities.append(
                [
                    sum(w * hist[label][word] / 16 for label, w in weights.items())
                    for word in outcomes
                ]
            )
        left, right = probabilities
        assert sum(left) == sum(right) == 1
        changes = [abs(x - y) for x, y in zip(left, right, strict=True)]
        tv = sum(changes) / 2
        assert (tv > 0) == (name != "bothCreditIntervals")
        j = changes.index(max(changes))
        comparisons[name] = dict(
            totalVariation=str(tv),
            outcome=outcomes[j],
            probabilities=[str(left[j]), str(right[j])],
        )

    pair = {}
    for policy in (0, 2):
        trial = archive[1500, policy, 2][1][13]
        issue, receipt, _, history = trial
        prev_issue, prev_receipt = prior_shared(trial)
        assert (prev_issue[4], issue[4]) == ((13, 1, 638), (13, 1, 639))
        assert prev_issue[2] == 1911 and issue[2] == 1913 and prev_receipt[2] == 1898
        assert receipt[0] == 4 and receipt[2] == (1900 if policy == 0 else 1901)
        pair[str(policy)] = dict(
            precedingEntryAt4=history[-1][3],
            incomingSlots=observations(trial)["doorAndReceiptCountsBySlot"][1:],
            creditsAt4=[prev_receipt[2], receipt[2]],
        )
    payloads = {t[0][5] for _, tapes in archive.values() for t in tapes.values()}
    assert payloads == {31} and len(archive) == 512
    return dict(
        profiles=len(observed),
        matchedProbes=len(archive) * len(callers),
        probePayload=31,
        contact13To4=pair,
        certificates=results,
        intervalControl=comparisons,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = audit(collect())
    output = json.dumps(result, indent=2) + "\n"
    dest = HERE / "results.json"
    if args.record:
        dest.write_text(output)
    assert dest.read_text() == output
    print(
        "Verified 1,024 paid probes, origin-free dose scores, withheld profiles and indistinguishable controls."
    )
