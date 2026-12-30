"""Commission paid switches and expose copies at 62737's own clock appointments."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
EXP = run_path(str(HERE.parent / "acquire.py"))
PAY = EXP["BASE"]["PAY"]
FORK = run_path(str(HERE.parent / "capture_work/acquire.py"))["KERNEL"]["fork"]
RIG = EXP["RIG"]
U, F, C, D = 62737, 62832, 63112, 64146
GATES = ((F, 3), (C, 1))
TERMINALS = ((62793, 63201), (62839, 63119), (U, U))
ARCHIVE = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))


def campaign(reverse, delay, arm):
    parent, coords, _ = EXP["WIDE"](44, reverse)
    homes = {int(home): i for i, home in enumerate(parent.a.names)}

    def index(name):
        return 2 * homes[name // 2] + name % 2

    def number(i):
        return 2 * int(parent.a.names[i // 2]) + i % 2

    def neighbours(station):
        return [number(int(i)) for i in parent.near[index(station)]]

    sites = {U, F, C, D}
    for site in (U, F, C, D, *TERMINALS[0], *TERMINALS[1]):
        sites.update(neighbours(site))
    chart = {str(n): [neighbours(n), [number(int(i)) for i in parent.priority[index(n)]]]
             for n in sorted(sites)}
    old = ARCHIVE[f"202/44/{int(reverse)}/{delay}"][arm]
    names, _, contacts = RIG["layout"](202)
    source = coords[RIG["CENTRE"]]
    motor = coords[contacts(RIG["CENTRE"])[1]]
    src_clock = 3 + list(parent.priority[source]).index(motor)
    if delay:
        while src_clock not in parent.words(source):
            parent.advance(limit=1, reverse=reverse)
    early = []
    for k in RIG["ARMS"][arm]:
        path = RIG["PATHS"][k]
        for x in path[:-1]:
            early.append(PAY(parent, coords[x]))
    assert early == old["early"]
    clock = 3 + chart[str(U)][1].index(C)
    ticks = int(np.count_nonzero(parent.words(index(U)) == clock))

    def buy(bank, name):
        ticket = PAY(bank, index(name))
        return list(map(int, ticket)) if ticket else None

    def local(bank, stations=sites):
        return {str(s): bank.words(index(s)).tobytes() for s in stations}

    def panel(bank, before):
        return {s: value[len(before[s]):].hex() for s, value in local(bank).items()}

    def recover(bank, target):
        bank.stock[index(target)] -= 1
        # The external commissioning purse takes its grant back here.

    def setting(bank, board):
        rotations = []
        for destinations in TERMINALS:
            steps = []
            for (sensor, job), target in zip(GATES, destinations, strict=True):
                initial = int(bank.hand[index(sensor)])
                steps.append((neighbours(sensor).index(target) - job + 1 - initial) % 3)
            rotations.append(steps)
        total = max(map(sum, rotations))
        turns = rotations[board][:]
        assert (total - sum(turns)) % 3 == 0
        turns[0] += total - sum(turns)
        setup = []
        assert total <= 4
        for sensor, count in zip((F, C, D), (*turns, 4 - total), strict=True):
            for _ in range(count):
                bank.stock[index(sensor)] += 1
                ticket = buy(bank, sensor)
                recover(bank, ticket[1])
                setup.append(ticket)
        assert np.array_equal(bank.stock[:-1], parent.stock[:-1])
        assert bank.stock[-1] == parent.stock[-1]
        changed = set(np.flatnonzero(bank.hand != parent.hand))
        assert changed <= {index(F), index(C), index(D)}
        return setup

    def dose(bank, source, sensor, desired):
        tickets = []
        delivered = 0
        while delivered < desired:
            bank.stock[index(source)] += 1
            ticket = buy(bank, source)
            tickets.append(ticket)
            if ticket[1] == sensor:
                delivered += 1
            else:
                recover(bank, ticket[1])
        return tickets

    def measure(bank):
        jobs = {}
        for sensor, _ in GATES:
            series = []
            while (ticket := buy(bank, sensor)) is not None:
                series.append(ticket)
            jobs[str(sensor)] = series
        return jobs

    def assay(board, reference, supplier=None, amounts=None, reset=False):
        b = FORK(parent)
        setup = setting(b, board)
        setup += setting(b, 2 if reset else board)
        assert len(setup) == 8
        start = local(b)
        arrivals = []
        if supplier is None:
            b.advance(limit=1, reverse=reverse)
        else:
            for name, (sensor, _), desired in zip(TERMINALS[supplier], GATES, amounts, strict=True):
                arrivals.extend(dose(b, name, sensor, desired))
        at = local(b)
        if supplier is None:
            expected = {str(n): reference[str(n)] for n in (U, F, C)}
            assert {str(n): at[str(n)][len(start[str(n)]):] for n in (U, F, C)} == expected
        outcome = measure(b)
        return {
            "setup": setup, "arrival": arrivals, "jobs": outcome,
            "conditioning": panel_from(start, opening), "input": panel_from(at, start),
            "output": panel(b, at),
        }

    trials, commissioning = {}, {}
    while ticks < 7 + delay:
        mark = len(parent.words(index(U)))
        parent.advance(limit=1, reverse=reverse)
        if clock not in parent.words(index(U))[mark:]:
            continue
        ticks += 1
        train = ticks == 1 and arm == "blank" and not delay and not reverse
        if not train and ticks not in (5 + delay, 6 + delay, 7 + delay):
            continue
        opening = local(parent)
        assert all(int(parent.stock[index(n)]) == 1 for n in (F, C))
        cut = {
            "prefix": {s: v.hex() for s, v in opening.items()},
            "initial": {str(s): [int(parent.a.stock[index(s)]), int(parent.a.hand[index(s)])]
                        for s in sites},
        }
        neutral = FORK(parent)
        neutral.advance(limit=1, reverse=reverse)
        reference = {s: b[len(opening[s]):] for s, b in local(neutral).items()}
        if train:
            for supplier in range(2):
                for nf in range(4):
                    for nc in range(3):
                        key = f"{supplier}/{nf}/{nc}"
                        commissioning[key] = [assay(k, None, supplier, (nf, nc)) for k in range(3)]
            commissioning["cut"] = cut
        else:
            cut["untouched"] = {s: b.hex() for s, b in reference.items()}
            cut["boards"] = [assay(k, reference) for k in range(3)]
            cut["reset"] = [assay(k, reference, reset=True) for k in range(2)]
            trials[ticks] = cut
    for p, name in names.items():
        assert old["books"][str(name)].startswith(parent.words(coords[p]).tobytes().hex())
    return chart, trials, commissioning


def panel_from(later, earlier):
    return {s: b[len(earlier[s]):].hex() for s, b in later.items()}


def main():
    exposure = {}
    calibration = None
    charts = None
    for reverse in range(2):
        for delay in range(2):
            for arm in RIG["ARMS"]:
                chart, rows, training = campaign(reverse, delay, arm)
                if training:
                    assert calibration is None
                    calibration = training
                if charts is None:
                    charts = chart
                assert charts == chart
                exposure[f"{reverse}/{delay}/{arm}"] = rows
            print("windows", 47 + 4 * reverse, "delay", delay, flush=True)
    raw = json.dumps(dict(chart=charts, commissioning=calibration, science=exposure),
                     sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "switches.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
