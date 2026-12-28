"""Verify the independent sign assays, finite price forecasts and guide-swap control."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
calibration = runpy.run_path(str(HERE.parent / "check.py"))
assay, meter, read_books, signed, trace = (
    calibration[k] for k in ("assay", "meter", "read_books", "signed", "trace")
)
SIGNS = [1, -1, 0]


def task_price(attempts, roster, detector, payee):
    for i, attempt in enumerate(attempts):
        local, paid = read_books(attempt["books"], roster)
        success = i == len(attempts) - 1
        assert attempt["status"] == (0 if success else 8)
        assert paid == (Counter({(detector, payee, 0): 1}) if success else Counter())
        if success:
            assert local[detector] == [("out", payee, 0)] and local[payee] == [
                ("in", detector, 0)
            ]
    return len(attempts) - 1


def seen_sign(inventory, base, legs, grants, roster, q, offsets):
    holdings = Counter(grants)
    for leg in legs:
        _, paid = read_books(leg, roster)
        for (u, v, _), n in paid.items():
            holdings[u] -= n
            holdings[v] += n
    after = assay(inventory, roster, offsets)
    # The paid legs verify that any newly occupied station has zero weight.
    # Hence the reader can recover the sign from the 85 first payees alone.
    assert all(n == 0 or q.get(u, 0) == 0 for u, n in holdings.items())
    return signed(sum(after[u] - base[u] for u in after))


def contrast(matrix):
    return matrix[0][0] - matrix[1][0] - matrix[0][1] + matrix[1][1]


def checked():
    archive = json.load(gzip.open(HERE / "books.json.gz"))
    guides = json.loads((HERE / "guides.json").read_text())
    detector, payee = archive["detector"], archive["payee"]
    sources = archive["sources"]
    probes = [line[0] for line in guides[0]]
    assert len(set(sources + probes)) == 6
    assert len(archive["panels"]) == 4
    matrices = {}
    answers = defaultdict(Counter)
    trials = 0
    for panel in archive["panels"]:
        g, pri = panel["guide"], panel["priority"]
        guide = guides[g]
        roster = panel["roster"]
        q, offsets = meter(roster, archive["support"], archive["reporters"])
        assert len(offsets) == 85 and len(q) == 36
        assert [signed(q.get(x, 0)) for x in sources] == SIGNS
        assert [signed(q.get(x, 0)) for x in probes] == SIGNS
        assert [line[0] for line in guide] == probes and len(set(map(len, guide))) == 1
        assert len(guide[0]) == 9
        assert all(len(set(line)) == len(line) for line in guide)
        assert all(
            set(x).isdisjoint(y) for i, x in enumerate(guide) for y in guide[i + 1 :]
        )
        base = assay(panel["openingInventory"], roster, offsets)

        def measure_task(arm):
            return task_price(arm, roster, detector, payee)

        def measure_sign(arm, legs, funding):
            return seen_sign(arm["inventory"], base, legs, funding, roster, q, offsets)

        assert measure_task(panel["blank"]) == 2
        # The receiver reached by each source's first and second issues is a calibration.
        next_receivers = {}
        for source, calibration_legs in zip(
            sources, panel["doubleSources"], strict=True
        ):
            destinations = []
            for leg in calibration_legs:
                path, _, _ = trace(leg, source, roster)
                assert len(path) == 2
                destinations.append(path[-1])
            assert destinations[0] == detector != destinations[1]
            next_receivers[source] = destinations
        pilot_branches = []
        for role, donors in (("probe", probes), ("source", sources)):
            for idx, donor in enumerate(donors):
                arm = panel["singles"][f"{role}{idx}"]
                leg = arm["leg"]
                path, _, _ = trace(leg, donor, roster)
                expected = guide[idx] if role == "probe" else [donor]
                assert path == expected + [detector]
                if role == "probe":
                    pilot_branches.append(path[-2])
                assert measure_sign(arm, [leg], [donor]) == SIGNS[idx]
                assert measure_task(arm["task"]) == 1
        matrix = [[None] * 3 for _ in SIGNS]
        observed = set()
        for arm in panel["runs"]:
            i, j, first = arm["source"], arm["probe"], arm["sourceFirst"]
            assert (i, j, first) not in observed
            observed.add((i, j, first))
            source, probe = sources[i], probes[j]
            pilots = [[source], guide[j]]
            if not first:
                pilots.reverse()
            visits = Counter()
            received = []
            for prefix, leg in zip(pilots, arm["legs"], strict=True):
                branch = prefix[-1]
                predicted = next_receivers[branch][visits[branch]]
                visits[branch] += 1
                path, local, _ = trace(leg, prefix[0], roster)
                assert path == prefix + [predicted]
                received += local.get(detector, [])
            assert len(received) in (1, 2) and all(
                k == "in" and u in sources and t == 0 for k, u, t in received
            )
            assert measure_sign(arm, arm["legs"], [source, probe]) == signed(
                SIGNS[i] + SIGNS[j]
            )
            price = measure_task(arm["task"])
            # Prediction fixed by independent single-input guides and twice-paid sources.
            assert price == int(pilot_branches[j] == source) == 2 - len(received)
            assert matrix[i][j] in (None, price)
            matrix[i][j] = price
            # Full local words, including paid task and all unsuccessful attempts.
            detector_pages = tuple(leg.get(str(detector), "") for leg in arm["legs"])
            task_history = tuple(
                (t["status"], t["books"].get(str(detector), "")) for t in arm["task"]
            )
            answers[pri, i, first, detector_pages, task_history][SIGNS[j]] += 1
            trials += 1
        assert len(observed) == 18 and matrices.setdefault(g, matrix) == matrix
    assert len(answers) == 36 and trials == 72
    assert all(
        counts in (Counter({0: 2}), Counter({1: 1, -1: 1}))
        for counts in answers.values()
    )
    assert sorted(matrices) == [0, 1]
    straight, crossed = matrices[0], matrices[1]
    contrasts = [contrast(straight), contrast(crossed)]
    assert contrasts == [2, -2]
    # A common interaction plus arbitrary offsets for each input separately has
    # the same 2x2 difference in either guide. Eight residuals give the sharp bound.
    error = Fraction(abs(contrasts[0] - contrasts[1]), 8)
    midpoint = [
        [Fraction(a + b, 2) for a, b in zip(x, y)] for x, y in zip(straight, crossed)
    ]
    assert (
        max(
            abs(a - b)
            for mat in matrices.values()
            for row, mid in zip(mat, midpoint)
            for a, b in zip(row, mid)
        )
        == error
    )
    return dict(
        detector=detector,
        taskPayee=payee,
        sources=sources,
        probes=probes,
        signOrder=SIGNS,
        guideContactsToBranch=8,
        paidTaskBlank=2,
        paidTaskEachSingle=1,
        jointExposures=trials,
        singleExposures=24,
        twoIssueCalibrations=12,
        reporterCount=85,
        localPriceMatrices=[straight, crossed],
        signedDoubleDifferences=contrasts,
        apparentBilinearCoefficients=[str(Fraction(c, 4)) for c in contrasts],
        commonInteractionMinimaxError=str(error),
        correctProbeSignWithGuideHidden=sum(max(c.values()) for c in answers.values()),
        enrolledWithGuideHidden=trials,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    assert __debug__
    result = checked()
    out = json.dumps(result, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(out)
    assert path.read_text() == out
    print(
        "Paid task matrices:",
        result["localPriceMatrices"],
        "common interaction error:",
        result["commonInteractionMinimaxError"],
    )
