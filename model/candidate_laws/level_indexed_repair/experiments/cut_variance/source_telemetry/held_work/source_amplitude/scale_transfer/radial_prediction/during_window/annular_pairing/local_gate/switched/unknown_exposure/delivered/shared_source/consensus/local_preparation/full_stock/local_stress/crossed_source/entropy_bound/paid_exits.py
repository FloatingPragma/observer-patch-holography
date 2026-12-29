"""Match all forty-eight inward rays from 229 to their last paid crossing."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
survey = run_path(str(HERE.parents[4] / "boundary_survey/read.py"))
source = run_path(str(HERE / "read.py"))


def partition(values):
    groups = defaultdict(list)
    for i, val in enumerate(values):
        groups[val].append(i)
    return list(groups.values())


def change(cells, before, after):
    with localcontext() as ctx:
        ctx.prec = 40
        result = Decimal(0)
        for cell in cells:
            old, new = (Decimal(sum(q[i] for i in cell)) for q in (before, after))
            result += old * old.ln() - new * new.ln()
        return result / sum(before)


def run():
    with gzip.open(HERE.parents[4] / "boundary_survey/books.json.gz", "rt") as f:
        archive = json.load(f)
    records = {}
    examples = {}
    for key, sites, cuts, gates, *_ in survey["cases"]():
        if key not in archive or not key.endswith("/annulus"):
            continue
        row = archive[key]
        region = cuts[8][0]
        mask = int(key.split("/")[1])
        counters = (
            {int(h): v for h, v in row["startCredits"].items()},
            {int(h): list(v) for h, v in row["startOrdinals"].items()},
            {int(h): v for h, v in row["startVersions"].items()},
        )
        observed = defaultdict(list)

        def save(i, ticket, payer_clock):
            observed[i].append((ticket, payer_clock))

        counts, parked, _ = survey["window"](
            sites,
            region,
            gates,
            229,
            None,
            row["calls"]["229/open"][0],
            counters,
            observe=save,
        )
        flights = [seq for seq in observed.values() if seq[0][0][3] in region]
        assert len(flights) == sum(counts) == 48 and not parked
        for flight in flights:
            assert (
                flight[0][0][0] == 229
                and flight[-1][0][0] in region
                and flight[-1][0][3] in gates
            )
            assert all(a[0][3] == b[0][0] for a, b in zip(flight, flight[1:]))
            assert all(ticket[3] in region for ticket, _ in flight[:-1])
        exits = tuple((seq[-1][0][0], seq[-1][0][3]) for seq in flights)
        paths = tuple(tuple((t[0], t[3]) for t, _ in seq) for seq in flights)
        tickets = tuple((seq[0], seq[-1]) for seq in flights)
        records[mask] = (
            tuple(counts),
            tuple(sorted(Counter(exits).items())),
            exits,
            paths,
            tickets,
        )
        if mask in (0, 1):
            examples[mask] = dict(
                firstLaunchAndExit=tickets[0], lastLaunchAndExit=tickets[-1]
            )
    atoms, _, cells = source["acquire_menu"]()["annulus"]
    pre = [source["GATES"][g][0] for _, g in atoms]
    post = [sum(source["GATES"][g]) for _, g in atoms]
    which = {i: k for k, cell in enumerate(cells) for i in cell}
    shared = change(cells, pre, post)
    output = {}
    for j, name in enumerate(
        (
            "fortyCounts",
            "edgeTotals",
            "orderedExits",
            "orderedInteriorPaths",
            "matchedEndpointTicketsAndLocalCredits",
        )
    ):
        values = [records[m][j] for m, _ in atoms]
        by_instrument = partition(values)
        joined = partition([(which[i], v) for i, v in enumerate(values)])
        delta = change(joined, pre, post)
        assert delta > Decimal("0.0001394069")
        output[name] = dict(
            placementClasses=partition([records[m][j] for m in range(16)]),
            instrumentEntropyChange=str(round(change(by_instrument, pre, post), 12)),
            joinedEntropyChange=str(round(delta, 12)),
            conditionalInstrumentChange=str(round(delta - shared, 12)),
        )
    assert output["fortyCounts"]["instrumentEntropyChange"] == str(
        round(Decimal(0), 12)
    )
    parity = [list(range(i, 16, 2)) for i in (0, 1)]
    assert all(row["placementClasses"] == parity for row in output.values())
    assert all(
        row["joinedEntropyChange"] == "0.007113244316" for row in output.values()
    )
    return dict(firstAndLastExamples=examples, readings=output)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    target = HERE / "paid-exits.json"
    if args.record:
        target.write_text(data)
    assert target.read_text() == data
    print(
        "Recovered all 768 launches and terminal paid crossings in the sixteen annular cases."
    )
