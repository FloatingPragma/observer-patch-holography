"""Acquire all eight books from the frozen bounded 1486 apparatus."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
SETUP = (
    LAW
    / "experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/acquire.py"
)
REG = json.loads((HERE / "PREREG.json").read_bytes())
OUT = HERE / "words.json.gz"


def collect(lab, layout, hands, marked, arm, reverse):
    u = lab["IDS"]
    ops = lab["N"]
    stock = layout.stock.copy()
    stock[u] = 1
    hand = layout.hand.copy()
    hand[u] = hands
    mask = layout.mask.copy()
    mask[:] = 0
    if marked:
        mask[19], mask[40] = 1, 2
    opening = replace(
        layout, stock=stock, hand=hand, mask=mask, sources=[19, 40] if marked else []
    )
    budget = {10: 312, 3: 312}
    quiet = ops["Settlement"](opening)
    quiet.advance(reverse=reverse)
    assert quiet.settled and not any(quiet.debit)
    bank = ops["reserve"](quiet, budget)
    old = [0] * len(u)
    answer = []
    for site in REG["purchases"].get(arm, [None] * 6):
        pay = {site: 104} if site is not None else {10: 52, 3: 52}
        assert {v: int(bank.stock[v]) for v in u} == dict.fromkeys(u, 1)
        ops["advance_reserved"](bank, pay, reverse=reverse)
        assert bank.settled
        current = [bank.words(v) for v in u]
        answer.append(
            [w[j:].tobytes().hex() for j, w in zip(old, current, strict=True)]
        )
        old = list(map(len, current))
    assert not bank.remaining and sum(sum(t) for t in bank.funding_log.values()) == 624
    assert all(bank.stock[v] == 1 for v in u)
    assert bank.stock[layout.sink] - stock[layout.sink] == 624
    assert sum(bank.debit) == sum(bank.debit[u])
    return answer


def capture():
    for name, digest in REG["files"].items():
        assert sha256((LAW / name).read_bytes()).hexdigest() == digest, name
    lab = run_path(str(SETUP))
    for reverse_priority in (False, True):
        layout = lab["apparatus"](reverse_priority)
        u = lab["IDS"]
        start = list(map(int, layout.hand[u]))
        assert start == REG["preparation"]["initial_hands"]
        for j in range(17):
            hands = start.copy()
            if j:
                k = (j - 1) // 2
                hands[k] = (hands[k] + 1 + (j - 1) % 2) % 3
            for marked in (False, True):
                for arm in ("A", "B", "null"):
                    args = lab, layout, hands, marked, arm
                    observed = collect(*args, False)
                    assert observed == collect(*args, True)
                    yield [reverse_priority, j, marked, arm, observed]
            print("completed", int(reverse_priority), j, flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = list(capture())
    assert len(rows) == 204
    data = json.dumps(rows, separators=(",", ":")).encode()
    print(len(data), sha256(data).hexdigest())
    if not OUT.exists():
        with OUT.open("xb") as stream:
            stream.write(compress(data, mtime=0))
    assert decompress(OUT.read_bytes()) == data


if __name__ == "__main__":
    main()
