"""Read reversed, equally funded probe orders on the original weighed captures."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
OUTLET = run_path(str(HERE.parent / "outlet_calibration/acquire.py"))
REST, METER = OUTLET["REST"], OUTLET["METER"]
M, W, K = (REST[k] for k in ("M", "W", "K"))
DONORS = {"A": 32676891, "B": 32674325}
SHAM = 32676884


def pay(lab, site):
    # Begin settled. At most one surplus is mobile, so each next payer
    # is forced. Use the same native paid service that produced the books.
    lab.funds(site, 1)
    while len(active := np.flatnonzero(lab.b.stock[: lab.b.a.sink] > 1)):
        assert len(active) == 1 and lab.b.stock[active[0]] == 2
        lab.command([int(active[0])])


def mark(lab):
    stock = lab.b.stock.copy()
    hand = lab.b.hand.copy()
    lab.funds(K, 3)
    targets = []
    for _ in range(3):
        lab.command([lab.ids[K]])
        targets.append(lab.ticket(K)[1])
    assert len(set(targets)) == 3 and W in targets
    for target in targets:
        lab.park(target)
    assert np.array_equal(hand, lab.b.hand)
    assert np.array_equal(stock[:-1], lab.b.stock[:-1])


def trial(source, resident, diagnostic, order):
    ids = source.ids
    lab = METER["Lab"](METER["clone"](source.b, ids, space=64, roster=ids), ids)
    assert lab.b.stock[ids[M]] == 0 and lab.b.stock[ids[SHAM]] == 0
    assert lab.b.stock[ids[K]] == 1 and lab.b.mask[ids[K]] == 0
    if resident:
        lab.funds(M, 1)
    old = lab.b.debit + lab.b.credit
    pay(lab, DONORS[order[0]])
    mark(lab)
    if not diagnostic:
        assert lab.b.stock[ids[SHAM]] == 0
    pay(lab, M if diagnostic else SHAM)
    mark(lab)
    pay(lab, DONORS[order[1]])
    assert lab.b.stock[lab.b.a.sink] - source.b.stock[lab.b.a.sink] == 6
    changed = (lab.b.stock != source.b.stock) | (lab.b.hand != source.b.hand)
    final = lab.price_state([lab.names[int(i)] for i in np.flatnonzero(changed[:-1])])
    return dict(books=lab.pages(old), final=final)


def panel(width, priority, cut):
    base, ids = REST["opening"](width, priority, cut, True)
    assert SHAM in REST["P"].chart(DONORS["A"]) and SHAM != REST["A"]
    parent = json.loads(gzip.decompress((HERE.parent / "reset.json.gz").read_bytes()))
    captures, trials, sites = {}, {}, set()
    for origin in ("flight", "local"):
        for arm in ("", "A", "B", "AB"):
            name = origin + "/" + (arm or "blank")
            lab, inlet = OUTLET["restored"](base, ids, origin, arm)
            assert inlet == parent[priority]["tests"][origin][arm]["capture"]
            captures[name] = inlet
            sites.update(inlet)
            for resident in (0, 1):
                for diagnostic in (0, 1):
                    for order in ("AB", "BA"):
                        key = f"{name}/{resident}/{diagnostic}/{order}"
                        result = trial(lab, resident, diagnostic, order)
                        sites.update(result["books"])
                        sites.update(result["final"])
                        trials[key] = result
    names = {i: u for u, i in ids.items()}
    chart = {
        u: [
            [names.get(int(i)) for i in row[ids[int(u)]]]
            for row in (base.near, base.priority)
        ]
        for u in sites
    }
    return dict(chart=chart, captures=captures, trials=trials)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    data = {}
    for priority in (0, 1):
        for cut in ("normal", "left", "right"):
            reading = panel(3, priority, cut)
            assert panel(5, priority, cut) == reading
            data[f"{priority}/{cut}"] = reading
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as outfile:
            outfile.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Both collars reproduced every capture, probe order and closing survey.")


if __name__ == "__main__":
    main()
