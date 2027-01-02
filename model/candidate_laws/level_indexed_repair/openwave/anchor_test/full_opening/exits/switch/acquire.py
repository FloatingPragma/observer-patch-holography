"""Record local appointments under the native rule. No lane reset between rounds."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
PLAN = "ac6de7d7fb935818f994176c53584398c09620aa7a52da68ae3733647891227e"
PAIRS = {1744: (34, 37), 519: (33, 34)}
TRIALS = list(product((1, 4), (1, 4), (5, 6)))
FUND = [32, 33, 35, 36] + list(range(32, 38)) * 2
BLIND = "34b6ebda73457defc2f018a33dc9359c6756a6d731bd6db0ad49200e3f29fa65"


def cut(bank):
    return (bank.credit[:38] + bank.debit[:38]).tolist()


def read(bank, before):
    return [bank.words(j)[i:].tobytes().hex() for j, i in enumerate(before)]


ECHO = "482e4b4ad96e2e6ee6226c25a94cd7551bdba4efb85b0c5675f681929eb41ead"
SIGNAL = [32, 33, 34, 35, 36] * 3 + [26, 30]


def trial(parent, pair, jobs, reverse, signals, blind=False):
    amount = 2 if blind else 5
    closing = ([0] * 4 + [1] * 5, [1]) if blind else ([0] + [1] * 6,)
    bank = LAB["reserve"](
        parent,
        list(pair)
        + len(signals) * (FUND + [34, 37] + [0, 1] * 6)
        + (len(signals) * SIGNAL if signals[0] else [])
        + [26],
    )

    def pay(grants=(), limit=-1):
        LAB["advance_reserved"](bank, grants, limit=limit, reverse=reverse)
        if limit == -1:
            assert bank.settled and bank.stock[:38].tolist() == [1] * 38

    def cleared(grants):
        start = cut(bank)
        pay(grants)
        return read(bank, start)

    setup = [cleared([u]) for u in pair]
    trials = []
    for donor, settings in zip(signals, jobs, strict=True):
        if donor:
            warm = SIGNAL.copy()
            warm.remove(donor)
            trials.append([cleared(warm), cleared([donor])])
        start = cut(bank)
        initial = bank.credit[:38].copy()
        due = dict(zip((34, 37, 0), settings, strict=True))
        triggers = {}
        pay(FUND, 0)
        while due and not bank.settled:
            pay(limit=1)
            batch = []
            for v, n in tuple(due.items()):
                count = int(bank.credit[v] - initial[v])
                if count >= n:
                    triggers[str(v)] = [count, cut(bank)[v] - start[v]]
                    batch.extend([v] * (amount if v == 0 else 1))
                    del due[v]
            if batch:
                pay(batch, 0)
        if due:
            return ["stalled", setup, trials, triggers, read(bank, start)]
        pay()
        trials.append([triggers, read(bank, start), *(cleared(g) for g in closing)])
    probe = cleared([26])
    assert not bank.remaining
    return [setup, trials, probe]


def capture(echo):
    assert sha256((HERE / "ECHO_PLAN.md").read_bytes()).hexdigest() == ECHO
    sequences = ((26, 30, 26), (30, 26, 30)) if echo else ((0, 0),)
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    panel = []
    for seed, pair in PAIRS.items():
        for flip in (False, True):
            parent = LAB["Settlement"](
                LAB["prepare"](
                    0, placement=1, stock=4, seed=seed, reverse_priority=flip
                )
            ).advance()
            results = []
            for order, sequence in product((pair, pair[::-1]), sequences):
                for job in TRIALS:
                    a, b = [
                        trial(parent, order, [job] * len(sequence), reverse, sequence)
                        for reverse in (False, True)
                    ]
                    results.append(
                        [order, job, a if a == b else {"traversals": [a, b]}]
                    )
            panel.append([seed, flip, read(parent, [0] * 38), results])
    return json.dumps(panel, separators=(",", ":"), sort_keys=True).encode()


def blind_capture():
    assert sha256((HERE / "BLIND_PLAN.md").read_bytes()).hexdigest() == BLIND
    options = list(product((2, 4), (1, 4), (2, 3)))
    data = []
    for flip in (False, True):
        parent = LAB["Settlement"](
            LAB["prepare"](0, placement=1, stock=4, seed=1744, reverse_priority=flip)
        ).advance()
        rows = []
        for jobs in product(options, repeat=2):
            a, b = [
                trial(parent, (37, 34), jobs, rev, (0, 0), True)
                for rev in (False, True)
            ]
            rows.append([jobs, a if a == b else {"traversals": [a, b]}])
        data.append([flip, read(parent, [0] * 38), rows])
    return json.dumps(data, separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    for test in ("books", "echo", "blind"):
        path = HERE / (test + ".json.gz")
        raw = blind_capture() if test == "blind" else capture(test == "echo")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert raw == decompress(path.read_bytes())
        print(
            sha256(raw).hexdigest(),
            len(raw),
            raw.count(b"stalled"),
            raw.count(b"traversals"),
        )
