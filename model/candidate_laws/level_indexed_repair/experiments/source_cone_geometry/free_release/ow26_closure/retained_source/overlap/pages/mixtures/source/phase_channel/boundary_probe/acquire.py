"""Send fresh one-grant probes after a locally selected or pilot report clears."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "acquire.py"))


def load(name):
    return json.loads(gzip.decompress((HERE.parent / name).read_bytes()))


def capture(width):
    dates = load("dates.json.gz")[str(width)]
    parity = load("reports.json.gz")[str(width)]
    rows = {}

    def survey(rig, cut, source, message, record):
        give, loc = rig["give"], rig["loc"]
        (z,) = (h for h in rig["homes"] if str(h).endswith("364096"))
        w = rig["w"]
        key = f"{source}/{message}"
        trials = {}
        for name, group in (("dates", dates), ("parity", parity)):
            for mode, report in group["tests"][key].items():
                # Each holder reads its own enrolled page from the prepared bank.
                sites = []
                choices = 3 if name == "dates" else 2
                for i, (home, author, date) in enumerate(report["meters"]):
                    side, role = divmod(i, choices)
                    stamp, issuer = divmod(
                        int(cut.page[loc(home), (0, 7)[side]]), 1 << 32
                    )
                    assert issuer and (rig["homes"][issuer - 1], stamp) == (
                        author,
                        date,
                    )
                    selected = (
                        stamp - 2
                        if name == "dates"
                        else (stamp % 2) ^ (mode == "reversed" and side == 0)
                    )
                    if mode.startswith("pilot"):
                        selected = int(mode[-2:][side])
                    if role == selected:
                        sites.append(home)
                assert len(sites) == 2 and sites == report["funded"]
                bank = give(cut, [h for h in sites for _ in range(16)])
                assert record(cut, bank) == report["words"]
                start = [int(bank.credit[loc(h)]) for h in (w, z)]
                frames = []
                for _ in range(16):
                    end = give(bank, [z])
                    assert end.settled and not end.remaining
                    frames.append(record(bank, end))
                    bank = end
                trials[name + "/" + mode] = {
                    "start": start,
                    "frames": frames,
                    "end": [int(bank.credit[loc(h)]) for h in (w, z)],
                }
        rows[key] = trials

    init = PREP["capture"](width, on_report=survey)
    assert init["shots"] == load("books.json.gz")[str(width)]["shots"]
    return {"roster": init["roster"], "w": init["w"], "runs": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record creates a missing archive.")
    data = {str(width): capture(width) for width in (3, 5)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Verified 1,824 fresh single-grant surveys after historical reports and pilots on two collars."
    )
