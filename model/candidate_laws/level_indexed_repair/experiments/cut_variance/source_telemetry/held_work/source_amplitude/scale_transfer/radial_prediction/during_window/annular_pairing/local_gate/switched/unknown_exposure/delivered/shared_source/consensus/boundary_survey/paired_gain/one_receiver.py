"""Give 93 two successive inner callers on one continuing annular or baseline science bank."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
mount = run_path(str(HERE.parent / "acquire.py"))
rig = mount["rig"]


def run():
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/baseline")
    result = {}
    complete = {}
    for arm, m, bank, _, report, gates, _, sites in mount["prefix"][
        "prepared_frames"
    ]():
        assert 93 in gates and 4 in region and 43 in region
        for caller_order in ((4, 43), (43, 4)):
            trial = rig["radial"]["reserve"](bank, {4: 96, 43: 96, 93: 5})
            marked, words = [], []
            for caller in caller_order:
                for _ in range(2):
                    start = rig["point"](trial)
                    rig["take"](trial, {caller: 48, 93: 1}, limit=0)
                    assert trial.funding_log[93, int(start[93])][-1] == 1
                    assert trial.funding_log[caller, int(start[caller])][-1] == 48
                    marked.append([int(start[93]), int(trial.credit[93])])
                    mount["move"](trial, {caller: 48}, ring=region)
                    words.append(rig["since"](trial, start))
            end = rig["point"](trial)
            rig["take"](trial, {93: 1}, limit=0)
            assert trial.funding_log[93, int(end[93])][-1] == 1
            marked.append([int(end[93]), int(trial.credit[93])])
            journal = list(trial.journal(93))
            assert journal[-1]["version"] == int(end[93])
            funds = tuple(
                (v, tuple(amounts))
                for (h, v), amounts in sorted(trial.funding_log.items())
                if h == 93
            )
            identity = (
                json.dumps(journal, sort_keys=True, separators=(",", ":")),
                funds,
            )
            local_id = complete.setdefault(identity, len(complete))
            result[f"{arm}/{m}/{caller_order[0]}"] = dict(
                reportCredits=report["receiverCredits"],
                clock93=marked,
                fullBook93=local_id,
                words=words,
            )
    assert len(result) == 64
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "one-books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified 64 four-frame continuing surveys for observer 93.")
