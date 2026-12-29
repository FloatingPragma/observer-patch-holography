"""Replay the same reporting frame and compare the two original local histories."""

from argparse import ArgumentParser
from collections import Counter
from itertools import islice, takewhile
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
rig = run_path(str(HERE.parents[1] / "acquire.py"))
common = run_path(str(HERE / "read.py"))
radial, native = rig["radial"], rig["native"]


def local_prefix(bank, h, stop):
    # Entries have local versions 0 (opening) through stop inclusive.
    grants = tuple(
        (v, tuple(amounts))
        for (site, v), amounts in sorted(bank.funding_log.items())
        if h == site and v <= stop
    )
    assert not hasattr(bank, "instrument") and h not in (0, bank.a.bea)
    # The ordinary journal at these two registers can be reconstructed exactly
    # from the common opening, peer addresses/slots and compact events. Directly
    # compare the expanded entries on the first case and when extending each class.
    tape = bytes(bank.words(h)[:stop])
    return tape, grants


def marked_frames():
    """Yield after the catchers' three-unit mark, before any source report."""
    cold = radial["Settlement"](
        radial["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    for key, sites, cuts, gates, prior, _, raw in rig["cases"]():
        seed, idx, arm = key.split("/")
        if seed != "1500" or arm not in ("baseline", "annulus"):
            continue
        mask = int(idx)
        wiring = rig["wiring"](sites, gates)
        base = radial["settle"](
            cold,
            [pair[(mask >> i) & 1] for i, pair in enumerate(radial["switches"](cold))],
        )
        assert rig["since"](base, rig["point"](cold)) == prior
        early, late = rig["funding"](raw["early"]), rig["funding"](raw["late"])
        budget = Counter(
            {h: 3 * (rig["SEAL"] * n + rig["TOTAL"]) for h, n in wiring[2].items()}
        )
        budget[43] += 25
        budget.update(early + late + list(rig["callers"]))
        budget.update({h: 5 for h in gates})
        bank = radial["reserve"](base, budget)
        rig["take"](bank, {h: 2 for h in gates}, limit=0)
        origin = rig["point"](bank)
        native["cohort"](bank, cuts[8][0], early)
        assert rig["since"](bank, origin) == raw["early"]
        rig["take"](bank, {h: 3 for h in gates}, limit=0)
        opened = rig["point"](bank)
        positions = {h: (int(origin[h]), int(opened[h])) for h in gates}
        yield key, arm, mask, bank, opened, positions, tuple(gates), wiring, sites


def prepared_frames():
    """Yield matched banks at 43's closing mark, before the four probe issues."""
    archive = common["source"]["reader"]["load"](HERE.parents[1] / "reports.json.gz")
    for (
        key,
        arm,
        mask,
        bank,
        opened,
        positions,
        gates,
        wiring,
        sites,
    ) in marked_frames():
        report = rig["deliver"](bank, wiring, positions, "before")
        assert all(archive[key]["before"][k] == v for k, v in report.items())
        yield arm, mask, bank, opened, report, tuple(gates), wiring, sites


def prefix_frames():
    out = {}
    examples = {4: {}, 43: {}}
    for arm, mask, bank, opened, report, _, _, _ in prepared_frames():
        contact = bytes.fromhex(report["words"]["4"])
        count = sum(1 for _ in takewhile(lambda w: w & 7 == 5, contact))
        assert count in (182, 183) and contact[count] & 7 == 3
        stops = {4: int(opened[4]) + count + 1, 43: report["receiverVersions"][1]}
        marks = {}
        for h in (4, 43):
            p = local_prefix(bank, h, stops[h])
            # Compare exact expanded journals and ledgers. Store one serialized
            # representative per distinct compact-prefix/ledger pair.
            entries = json.dumps(
                list(islice(bank.journal(h), stops[h] + 1)),
                sort_keys=True,
                separators=(",", ":"),
            )
            assert json.loads(entries)[-1]["version"] == stops[h]
            previous = examples[h].setdefault(p, entries)
            assert previous == entries
            marks[h] = (entries, p[1])
        out[arm, mask] = marks
    return out


def run():
    rows = prefix_frames()
    assert len(rows) == 32
    out = {}
    for arm in ("baseline", "annulus"):
        left, right = ([rows[arm, i][h] for i in range(16)] for h in (4, 43))
        groups = common["partition"](left, right)
        rare = {0, 1, 4, 5}
        out[arm] = dict(
            localClassSizes=[
                sorted(v.bit_count() for v in common["local_cells"](side))
                for side in (left, right)
            ],
            commonClasses=groups,
            derivativeCoefficientsOfLn2AndLn3=[
                str(x) for x in common["slope"](groups, rare)
            ],
        )
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = run()
    out = json.dumps(result, indent=2, sort_keys=True) + "\n"
    dest = HERE / "prefixes.json"
    if args.record:
        dest.write_text(out)
    assert dest.read_text() == out
    print({name: r["derivativeCoefficientsOfLn2AndLn3"] for name, r in result.items()})
