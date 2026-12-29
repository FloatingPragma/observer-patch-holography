"""Rebuild the crossed-clock frame for the neighbouring peer-period replay."""
import argparse
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def build():
    contacts = run_path(str(HERE / "read.py"))["verify"]()
    def dates(station):
        return ", ".join(str(c["arrived"]) for c in contacts if c["receiver"] == station)
    return {
        "label": "Compare the two receivers’ clocks",
        "substrate": "Use the six mutual payments between 13 and 26 on release 36. Match the numbered ticket at both ends.",
        "observer": "26 counts one receipt interval while 13 counts two. The next exchange gives 13 one interval while 26 counts two.",
        "clock": "Each observer dates actual receipts from its neighbour. Their clock origins are independent.",
        "reading": "If both callers maximize proper time on their round trips, no constant positive duration per receipt at each station can fit both comparisons. The books still allow both steady and stretched return periods.",
        "values": [{"label": "Receipts from 26 on 13’s clock", "value": dates(13)},
                   {"label": "Receipts from 13 on 26’s clock", "value": dates(26)},
                   {"label": "Periods in the two fitted controls", "value": "2, 2 versus 2, 4"}],
        "evidence": "../crossed_clocks/README.md",
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the source records.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate the archived viewer data.")
    body = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "card.json"
    if parser.parse_args().write:
        path.write_text(body)
    elif path.read_text() != body:
        raise SystemExit(f"{path.name} differs from the verified evidence.")
