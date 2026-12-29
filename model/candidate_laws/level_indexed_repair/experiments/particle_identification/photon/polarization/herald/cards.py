"""Generate the three Collider cuts from the native and unrestricted source records."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def value(label, pair):
    return {"label": label, "value": f"{pair[0]} / {pair[1]}"}


def build():
    full, early, late, mixed, _, _, _, _ = runpy.run_path(str(HERE / "read.py"))[
        "audit"
    ]()
    return {
        "id": "polarization-herald",
        "title": "Does deciding before the analyzer change the answer?",
        "rows": ["OW-29"],
        "preparation": "Each of four source settings offers one of two physical donors. Observer 12 can admit the run before either of the two oblique-polarization queries begins.",
        "scope": "These are finite scores for the installed donor source and the specified local records. Its optical axes are assigned. A freely propagating transverse electromagnetic field remains open.",
        "frames": [
            {
                "label": "Listen before funding",
                "substrate": "A source grant runs first. Only a first receipt at 12 from 25 or 27 opens the four-grant analyzer. A final payment from 5 closes every run.",
                "observer": "12 admits half of the offers at each source setting on each query. Observer 0 answers the requested bit from its first analyzer receipt.",
                "clock": "At 12 the qualifying source receipt has local credit 1904. A silent source still gets its closing receipt at 1904.",
                "reading": "The upstream gate preserves the unrestricted fraction of correct answers. Each donor fixes one bit and leaves the other equally likely.",
                "values": [
                    value("Unrestricted, correct / accepted", full),
                    value("Upstream gate, correct / accepted", early),
                ],
            },
            {
                "label": "Select after the answer",
                "substrate": "Return to all 16 unrestricted offers. Select among observer 0’s first receipts using a rule specific to the query.",
                "observer": "The two rules retain the same total number of offers. The later rule loses every trial at two source settings on the first query.",
                "clock": "0 dates the receipt used to select the event after the chosen analyzer has run.",
                "reading": "The higher fraction comes from changing which answers enter the denominator.",
                "values": [
                    value("Early, correct / accepted", early),
                    value("Late, correct / accepted", late),
                ],
            },
            {
                "label": "Count every offered setting",
                "substrate": "Weight the late rule 15 times and keep all outcomes on a sixteenth copy of the same enrolled cases.",
                "observer": "0 now has accepted records at every source setting on both queries. Their efficiencies still differ.",
                "clock": "The weighted replay reuses the same recorded source and detector cuts.",
                "reading": "The pooled score exceeds the ideal oblique-polarization fraction. If each of the four poles has equal acceptance within each query, these tickets allow at most 75%.",
                "values": [
                    value("Correct / accepted", mixed),
                    value("Accepted / offered", (mixed[1], 256)),
                ],
            },
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = json.dumps(build(), indent=2, ensure_ascii=False) + "\n"
    replay = HERE / "replay.json"
    if args.check:
        assert data == replay.read_text()
    else:
        replay.write_text(data)
