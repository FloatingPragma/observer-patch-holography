"""Pay through one former buyer and interrogate frozen copies with the old Z drive."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
RIG, LAB = A["RIG"], A["LAB"]
N, W, P, Z = A["CAL"]["CREW"]
BUY = {W: 32670726, P: 33360896, Z: 33358338}
CREW = (N, W, P, Z)
WATCH = sorted({v for u in (*CREW, *BUY.values()) for v in (u, *RIG["PEERS"](u))})


def clone(lab):
    bank = LAB["clone"](lab.b, lab.ids, space=480, roster=WATCH)
    return LAB["Lab"](bank, lab.ids)


def purchase(lab, donor, active):
    b = lab.b
    counts = b.credit + b.debit
    lab.funds(donor, 1)
    tickets = []
    while True:
        hot = [u for u in active if b.stock[lab.ids[u]] > 1]
        if not hot:
            break
        assert len(hot) == 1 and len(tickets) < 80
        (u,) = hot
        lab.command([lab.ids[u]])
        tickets.append(lab.ticket(u))
    return dict(tickets=tickets, words=lab.pages(counts))


def trial(base, leaf, feedback):
    lab = clone(base)
    active = (*CREW, BUY[leaf]) if feedback else CREW
    drive, tests = [], {}
    for n in range(48 if feedback else 55):
        if n:
            drive.append(purchase(lab, leaf, active))
        if n in (0, 18, 47):
            probe = clone(lab)
            tests[n] = [purchase(probe, Z, CREW) for _ in range(18)]
    return dict(drive=drive, tests=tests)


def campaign(mount):
    width, sense = map(int, mount.split("/"))
    _, (cut,) = RIG["FORK"]["catch"](width, sense, P, True, stop_numbers=(7,))
    base, prep = RIG["commissioned"](cut, N)
    graph = {
        u: [
            [base.names.get(int(x)) for x in col[base.ids[u]]]
            for col in (base.b.near, base.b.priority)
        ]
        for u in WATCH
    }
    rows = {
        name: {setting: trial(base, u, setting == "pay") for setting in ("stop", "pay")}
        for name, u in zip("WPZ", (W, P, Z), strict=True)
    }
    signs = {}
    for mode, workers in (("stop", CREW), ("pay", (*CREW, BUY[W]))):
        signs[mode] = {}
        for name, donor in (("blank", None), ("W", W), ("P", P), ("Z", Z)):
            lab = clone(base)
            load = None if donor is None else purchase(lab, donor, workers)
            signs[mode][name] = dict(
                load=load, drive=[purchase(lab, W, workers) for _ in range(24)]
            )
    return dict(preparation=prep, chart=graph, rows=rows), signs


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    runs = {key: campaign(key) for key in ("5/1", "6/-1")}
    for i, filename in enumerate(("buyers.json.gz", "signs.json.gz")):
        raw = json.dumps(
            {k: v[i] for k, v in runs.items()}, sort_keys=True, separators=(",", ":")
        ).encode()
        path = HERE / filename
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
    print(
        "Reproduced both mountings, three return links, two sign comparisons and passive controls."
    )
