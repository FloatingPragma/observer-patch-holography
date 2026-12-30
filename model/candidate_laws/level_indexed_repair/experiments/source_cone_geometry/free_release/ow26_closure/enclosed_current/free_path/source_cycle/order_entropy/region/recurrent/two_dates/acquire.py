"""Pay for both local probes on one continuing bank, with and without a source."""

from argparse import ArgumentParser
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "acquire.py"))
BASE = SURVEY["BASE"]


def run():
    panels = json.loads(
        gzip.decompress((HERE.parents[3] / "books.json.gz").read_bytes())
    )
    cycles = json.loads(gzip.decompress((HERE.parent / "cycles.json.gz").read_bytes()))
    result = {}
    for key, panel in panels.items():
        seed, reverse = map(int, key.split("/"))
        bare = BASE["make_opening"](seed, bool(reverse), panel)
        sites = panel["sites"]
        data = {}
        for name, row in cycles[key].items():
            # Enrol only the previously observed recurrent settings. The old
            # books decide enrollment independently of any new detector outcome.
            again = "".join(
                str(bytes.fromhex(shot["words"][str(u)])[0])
                for u, shot in zip(sites, row["after"], strict=True)
            )
            if name != again:
                continue
            hand = bare.a.hand.copy()
            hand[sites] = list(map(int, name))
            origin = BASE["LAB"]["Settlement"](replace(bare.a, hand=hand)).advance()
            assert origin.settled and not origin.credit.any() and not origin.debit.any()
            trials = {}
            for detector in sites[1:]:
                arms = {}
                for donor in (None, *(v for v in sites if v != detector)):
                    current = origin
                    admissions = (
                        (detector, detector)
                        if donor is None
                        else (detector, donor, detector)
                    )
                    shots = []
                    for payer in admissions:
                        begin = int(current.credit[payer] + current.debit[payer])
                        current, shot = BASE["pay"](current, payer, sites)
                        assert current.funding_log[payer, begin] == (1,)
                        assert shot["loss"] == 1 and all(
                            current.stock[h] == 1 for h in sites
                        )
                        shots.append(shot)
                    funding = sorted(
                        (u, cut, *units)
                        for (u, cut), units in current.funding_log.items()
                    )
                    assert len(funding) == len(admissions)
                    arms["blank" if donor is None else str(donor)] = dict(
                        funding=funding, shots=shots
                    )
                trials[str(detector)] = arms
            data[name] = trials
        assert len(data) == 54
        result[key] = data
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    output = HERE / "books.json.gz"
    if args.record:
        with output.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(output.read_bytes()) == raw
    print("All 2,592 probe pairs and funded middle interventions reproduced.")
