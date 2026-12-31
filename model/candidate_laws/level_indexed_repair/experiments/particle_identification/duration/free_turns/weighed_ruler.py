"""Buy work distances on the parked copy of the B release."""

import argparse
import gzip
from hashlib import sha256
import json
from runpy import run_path
from pathlib import Path

HERE = Path(__file__).resolve().parent
bench = run_path(str(HERE / "bond.py"))
S, P, N, LAB, SOURCE, FREE, OLD = (
    bench[k] for k in ("S", "P", "N", "LAB", "SOURCE", "FREE", "OLD")
)
W = run_path(str(HERE / "weighed_time.py"))


def mount(width, reverse):
    load = SOURCE["READ"]["load"]
    previous = load(OLD / "books.json.gz")["3/0/0"]
    captures = load(OLD.parents[1] / "books.json.gz")["3/0/0"]
    flight = W["R"]["load"]("bond.json.gz", "528d173c1248b95cd4238e9143caff463e65e33235765082def9c3e8f5fa4fd1")
    quiet = flight["0"]["runs"][f"flight/{N}/9"]
    base, ids, dist = bench["base_at"](width, 0)
    source = bench["paid_source"](base, ids, captures, "flight", "flight", "B", reverse)
    bank = S["prepare"](source, previous["runs"][f"flight/{N}/1"], N)
    start = LAB["current"](bank)
    jobs = []
    for r in range(1, 9):
        bench["extend"](bank, jobs, dist, r)
    assert jobs == quiet["jobs"] and bank.pages(start) == quiet["setup"]
    trial = FREE["release"](bank, False, False, reverse)
    assert not trial.pop("setup")
    assert all(trial[k] == quiet[k] for k in trial)
    return bank, sorted(map(int, quiet["residents"]))


def buy(bank, u, dose, reverse, chart):
    fork = S["clone"](bank)
    fork.funds(u, dose)
    run = FREE["release"](fork, False, False, reverse)
    assert not run["setup"]
    for k in run["books"]:
        x = int(k)
        assert [fork.names.get(int(j)) for j in fork.b.near[fork.ids[x]]] == [
            None if P.drain(v//2) else v for v in P.chart(x)]
        ports = [-1 if P.drain(v//2) else v for v in P.chart(x)]
        order = [fork.names.get(int(j), -1) for j in fork.b.priority[fork.ids[x]]]
        assert order == sorted(ports, reverse=True)
        assert chart.setdefault(k, [ports, order]) == [ports, order]
    return run["books"]


def collect():
    chart, panels = {}, {}
    for width, reverse in ((16, False), (18, True)):
        bank, sites = mount(width, reverse)
        assert len(sites) == 122
        assert buy(bank, N, 1, reverse, chart) == W["flight_books"]()
        for dose in (6, 12):
            for u in sites:
                books = buy(bank, u, dose, reverse, chart)
                assert panels.setdefault(f"{dose}/{u}", books) == books
    return dict(chart=chart, panels=panels)


def main(record):
    data = collect()
    path = HERE / "weighed_ruler.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(len(data["chart"]), path.stat().st_size, sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    main(parser.parse_args().record)
