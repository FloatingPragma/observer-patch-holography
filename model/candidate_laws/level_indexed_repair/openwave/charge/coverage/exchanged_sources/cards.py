"""Build the exchanged-source replay from the checked Level 0 outlet records."""
import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def collector_debits(trial):
    return [sum((word & 7) == 1 for word in bytes.fromhex(page))
            for page in trial["words"][32:38]]


def build():
    run_path(str(HERE / "check.py"))["analyze"]()
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        data = json.load(stream)
    trials = {tuple(row["grants"]): row for row in data["common"]["probes"]}
    singles = [32 + collector_debits(trials[(u,)]).index(1) for u in (0, 1)]
    doubles = [collector_debits(trials[(u, u)]) for u in (0, 1)]
    assert doubles[0] == doubles[1]
    cycles = [collector_debits(trials[(u,) * 162]) for u in (0, 1)]
    pairs = [(0, 1), (20, 33), (21, 32), (26, 37), (27, 36)]
    links = []
    for left, right in pairs:
        a, b = [32 + collector_debits(trials[(u,)]).index(1) for u in (left, right)]
        assert collector_debits(trials[(left, left)]) == collector_debits(trials[(right, right)])
        links.append(f"{a}–{b}")
    return {
        "id": "exchanged-sources",
        "title": "What can the outlets tell when two sources are exchanged?",
        "rows": ["OW-01", "OW-12"],
        "preparation": "On whole Level 0 opening 5007, start each trial from the same seven-grant preparation. Swap the source of the next grant between paired working stations.",
        "scope": "These observations test how outlet readings compose on a specified population and detector. Assigning them electric charges requires a separate physical assay.",
        "frames": [
            {
                "label": "Exchange the sources after seven grants",
                "substrate": "Clear the sphere after each of seven preparation grants. Then test one grant at each of the 38 working stations on separate copies.",
                "observer": "At every paired station, exchanging the source exchanges the new issue and receipt records. The two source stations retain their distinct earlier books.",
                "clock": "At either 0 or 1, its single-grant challenge spans local credits 109 to 112.",
                "reading": "Each source reaches a different outlet in 117 payments. Omitting the last preparation grant makes both reach 32, in 99 and 92 payments.",
                "values": [{"label": "Least grants to achieve paired ready doors", "value": str(len(data["common"]["grants"]))},
                           {"label": "Collection sites for sources 0 and 1", "value": ", ".join(map(str, singles))}],
            },
            {
                "label": "Give the same source two pulses",
                "substrate": "Admit two grants at 0 or two at 1, clearing between grants. Read the six outlets on the same prepared cut.",
                "observer": "Each outlet sees the same ordered debit doors and receipt positions across the two trials. At 34 the first payer enters through different inlets.",
                "clock": "Keep the ordinal of each receipt in each outlet’s own book.",
                "reading": "A meter assigning one unit to a debit at 34 and half at 35 gives 1 and ½ on the single pulses, then 1½ on both doubles. Measuring the payer distinguishes the doubles.",
                "values": [{"label": "Double-pulse debits at 32 through 37", "value": ", ".join(map(str, doubles[0]))},
                           {"label": "First inlet at 34 for the doubles", "value": "0 versus 1"}],
            },
            {
                "label": "Compare the doubles across all six outlets",
                "substrate": "Repeat each of ten source programs from the common cut. On each of five pairs the singles hit different outlets and the two repeated-source programs give identical counts.",
                "observer": "The six outlets count their own collection debits. Compare all six counts together at the end of each program.",
                "clock": "Keep both grants in each enrolled double and wait for collection before comparing.",
                "reading": "If one fixed real-valued meter reads only these counts and adds on repetition, each equal double forces equal readings on its two singles. The five links then force the same single-pulse reading on all 38 sources.",
                "values": [{"label": "Outlet pairs linked by equal doubles", "value": ", ".join(links)},
                           {"label": "Sources tested with a single grant", "value": str(sum(len(key) == 1 for key in trials))}],
            },
            {
                "label": "Restore the doors after a full cycle",
                "substrate": "Give 162 individually cleared grants at the same source and check the ready doors after the last issue.",
                "observer": "All six outlets count their own collection debits. Exchanging the source exchanges their alternating totals.",
                "clock": "Count the full enrolled cycle before comparing the two trials.",
                "reading": "The earlier meter again gives 1 and ½ per restored cycle. A physical charge measurement must establish which preparation gives its unit.",
                "values": [{"label": "Outlet counts after 162 grants at 0", "value": ", ".join(map(str, cycles[0]))},
                           {"label": "Outlet counts after 162 grants at 1", "value": ", ".join(map(str, cycles[1]))}],
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the source records.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate the archived viewer data.")
    body = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if parser.parse_args().write:
        path.write_text(body)
    elif path.read_text() != body:
        raise SystemExit(f"{path.name} differs from the verified evidence.")
