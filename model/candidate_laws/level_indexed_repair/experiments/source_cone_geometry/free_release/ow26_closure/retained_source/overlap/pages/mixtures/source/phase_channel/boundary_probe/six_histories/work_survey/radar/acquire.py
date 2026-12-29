"""Send single-grant queries and branch off one paid target answer on the same receipt cuts."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "acquire.py"))
PREP, load = SURVEY["PREP"], SURVEY["load"]
N = 24


def capture(width):
    work = load(HERE.parent / "books.json.gz")[str(width)]
    landmarks = work["landmarks"]
    standards = load(SURVEY["PHASE"] / "dates.json.gz")[str(width)]["tests"]
    settings = {}
    rows = {}

    def visit(rig, cut, source, message, record):
        if (source, message) not in SURVEY["SIX"]["SECTOR"]:
            return
        hname = source + "/" + message
        std = standards[hname]["ordinary"]
        give, loc = rig["give"], rig["loc"]
        selectors = []
        for i, (holder, author, stamp) in enumerate(std["meters"]):
            side, role = divmod(i, 3)
            value, owner = divmod(int(cut.page[loc(holder), (0, 7)[side]]), 1 << 32)
            assert owner and rig["homes"][owner - 1] == author and value == stamp
            if role == value - 2:
                selectors.append(holder)
        assert selectors == std["funded"]
        start = give(cut, [h for h in selectors for _ in range(16)])
        report = record(cut, start)
        assert report == std["words"]
        assert work["cases"][hname]["ordinary"]["to_z"] == report[str(landmarks[-1])]

        def clock(b):
            return [int(b.credit[loc(v)]) for v in landmarks]

        def pulse(b, h):
            assert b.settled and not b.remaining
            new = give(b, [h])
            assert new.settled and not new.remaining
            return new, dict(words=record(b, new), clocks=clock(new))

        assert not record(start, give(start, []))
        drivers = []
        for i, anchor in enumerate(landmarks):
            bank = start
            shots = []
            for _ in range(N):
                prior = clock(bank)
                nxt, query = pulse(bank, anchor)
                replies = {}
                for j, target in enumerate(landmarks):
                    if i == j or prior[j] == query["clocks"][j]:
                        continue
                    _, answer = pulse(nxt, target)
                    _, control = pulse(bank, target)
                    replies[str(j)] = dict(answer=answer, no_query=control)
                shots.append(dict(query=query, replies=replies))
                bank = nxt
            drivers.append(shots)
        payload = dict(
            start=clock(start), report=report[str(landmarks[-1])], drivers=drivers
        )
        if hname == "00/11" or hname == "01/11":
            print(
                width,
                hname,
                "checked",
                sum(len(s["replies"]) for arm in drivers for s in arm),
                "target contacts",
                flush=True,
            )
        key = next((name for name, prior in rows.items() if payload == prior), hname)
        rows[key] = payload
        settings[hname] = key

    base = PREP["capture"](width, on_report=visit)
    assert base["shots"] == load(SURVEY["PHASE"] / "books.json.gz")[str(width)]["shots"]
    assert len(settings) == 6
    return dict(
        landmarks=landmarks, roster=base["roster"], settings=settings, rows=rows
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(
        {str(w): capture(w) for w in (3, 5)}, sort_keys=True, separators=(",", ":")
    ).encode()
    dst = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
    print("All post-report launches, paid replies and query-off controls reproduced.")
