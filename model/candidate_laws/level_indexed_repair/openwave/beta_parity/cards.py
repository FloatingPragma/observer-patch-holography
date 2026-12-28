"""Produce the mirror-control replay from the independently checked 2181 books."""
import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def replay(summary):
    ex = summary["example"]
    c = summary["comparisons"]
    clock = (f'{summary["receiver"]} counts a hit when {summary["signalPayer"]} pays '
             f'before the closing receipt from {summary["closingPayer"]}.')
    def card(label, preparation, reading, values):
        return dict(label=label, substrate=preparation, observer=f'Observer {summary["receiver"]}',
                    clock=clock, reading=reading,
                    values=[dict(label=k, value=str(v)) for k,v in values])
    def pair(arm):
        return " / ".join(map(str, arm))

    return dict(id="beta-parity", rows=["OW-25"],
                title="Does the directional preference survive a mirror?",
                preparation="Read opposite turns and apertures on the same enrolled polar sources of the complete Level 3 setup.",
                scope="These measurements distinguish orbital steering and a detector-lead exchange. A parity-violating neutron decay requires an independently tagged weak transition.",
                frames=[
                    card("Reverse the turn on one launch",
                         f'Launch around pole {ex["launch"]} and select apertures {ex["analyzer"]} and {ex["opposedAnalyzer"]}.',
                         "The favoured direction switches when the mounted turn is reversed.",
                         [("Forward turn", pair(ex["original"][0])), ("Reverse turn", pair(ex["original"][1])),
                          ("Directional odds ratio", ex["naiveRatio"])]),
                    card("Mirror the polar launch",
                         f'Use the independently mounted opposite source at pole {ex["mirrorLaunch"]}, keeping the same two turn senses.',
                         "The counts exchange sides. The combined comparison agrees with parity symmetry.",
                         [("Forward turn", pair(ex["mirror"][0])), ("Reverse turn", pair(ex["mirror"][1])),
                          ("Paired ratio", ex["pairedRatio"]), ("Held counts matched", c["heldCounts"])]),
                    card("Exchange the detector leads",
                         "On the opposite launch swap which actual aperture book is scored for each bearing.",
                         "The six enrolled outcomes per setting remain accounted for. A direct calibration sector reveals the exchanged leads.",
                         [("Paired ratio with exchanged leads", ex["exchangedRatio"]),
                          ("Direct sector, ordinary leads", pair(ex["directStandard"])),
                          ("Comparisons changed", f'{c["changedByLeadSwap"]} / {c["pairedComparisons"]}')])])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    result = runpy.run_path(str(HERE / "mirror.py"))["read"]()
    raw = json.dumps(replay(result), indent=2, ensure_ascii=False) + "\n"
    path = HERE / "replay.json"
    if parser.parse_args().record:
        with path.open("x") as f:
            f.write(raw)
    assert path.read_text() == raw
    print("Three frames match the clocked mirror comparison.")
