"""Run the registered two-arm races through the ordinary native settlement."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "shells.py"))
A = run_path(str(HERE / "arms.py"))
LAB, SOURCE, FREE, P, OLD = (S[k] for k in ("LAB", "SOURCE", "FREE", "P", "OLD"))
N, K, B, Z, X, Y = (A[k] for k in "NKBZXY")


def bench(base, ids, old, cap, arm, backwards):
    bought, record = LAB["restored"](base, ids, "local" if arm == "local" else "flight",
                                     "" if arm == "blank" else "B")
    assert record == cap["singles"][arm]["capture"]
    lab = SOURCE["copy"](bought)
    for u in cap["fill"]:
        lab.funds(u, 1)
    assert SOURCE["settle"](lab, backwards) == cap["singles"][arm]["paid"]
    bank = S["prepare"](lab, old["runs"][f"{arm}/0/1"], 0)
    # Face the junction first. Buy the two intervening issues with
    # replacement funds so the original work balance is still available.
    start = LAB["current"](bank)
    jobs = []
    bank.park(Y)
    bank.face(Z, N, jobs)
    for v in (K, B):
        bank.funds(N, 1)
        bank.command([ids[N]])
        ticket = bank.ticket(N)
        assert ticket[1] == v
        bank.park(v)
        jobs.append(["turn", ticket])
    if arm == "blank":
        bank.funds(N, 1)
    bank.command([ids[N]])
    transfer = bank.ticket(N)
    assert transfer[1] == Z
    if arm == "blank":
        bank.park(Z)
    jobs.append(["turn" if arm == "blank" else "sale", transfer])
    assert bank.b.stock[ids[N]] == 1 and bank.b.stock[ids[Z]] == 1 + (arm != "blank")
    return bank, dict(jobs=jobs, pages=bank.pages(start))


def run(bank, settings, root, amount, backwards):
    buyer = S["clone"](bank)
    start = LAB["current"](buyer)
    jobs = []
    for u, v in settings.items():
        buyer.face(u, v, jobs)
    buyer.funds(root, amount)
    setup = buyer.pages(start)
    row = FREE["release"](buyer, False, False, backwards)
    assert not row.pop("setup")
    return dict(jobs=jobs, pages=setup, **row)


def panel(width, priority, backwards, old, cap):
    base, ids = LAB["REST"]["opening"](width, priority, "normal", True)
    flight, setup = bench(base, ids, old, cap, "flight", backwards)
    bank = {"flight": flight}
    data = {"bench": {"flight": setup}, "stars": [], "races": {}, "controls": {}}
    for arm in ("local", "blank"):
        bank[arm], data["bench"][arm] = bench(base, ids, old, cap, arm, backwards)
    doors = {u: list(P.chart(u)) for u in ids if not P.drain(u//2)}
    science, ladder = A["menu"](doors)
    calibration = S["clone"](flight)
    calibration.park(Z)
    for u, v, w in A["stars"](doors, science, ladder):
        data["stars"].append(run(calibration, {u: v, v: u, w: u}, u, 2, backwards))
    for i, t in enumerate(science):
        for delta in (-1, 0, 1):
            settings = A["settings"](t) | A["settings"](ladder[len(t)+delta])
            key = f"{i}/{delta}"
            data["races"][key] = run(flight, settings, Z, 1, backwards)
            if delta == 0:
                data["controls"][str(i)] = {
                    "local": run(bank["local"], settings, Z, 1, backwards),
                    "single": run(flight, settings, Z, 0, backwards),
                    "blank": run(bank["blank"], settings, Z, 1, backwards),
                    "quiet": run(bank["blank"], settings, Z, 0, backwards),
                }
    return data


def main(record):
    load = SOURCE["READ"]["load"]
    old = load(OLD / "books.json.gz")
    cap = load(OLD.parents[1] / "books.json.gz")
    data = {}
    for p in (0, 1):
        for width, earlier in ((11, 3), (13, 5)):
            for reverse in (0, 1):
                key = f"{earlier}/{p}/{reverse}"
                trial = panel(width, p, reverse, old[key], cap[key])
                assert data.setdefault(str(p), trial) == trial
                print("Verified", width, p, reverse, flush=True)
    path = HERE / "fork.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(parser.parse_args().record)
