"""Rebuy each held contact at the actual receipt on its own original flight."""

from contextlib import contextmanager
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
M, COAST, BASE, DRV = [LAB[k] for k in ("M", "COAST", "BASE", "DRV")]


@contextmanager
def survey_receipts(ids, tag):
    fork = BASE["FORK"]
    native = DRV["native"]
    advance = native().advance
    state = {}
    surveys = []

    def capture(parent):
        b = fork(parent)
        state.update(bank=b, start=b.credit + b.debit)
        return b

    def step(*args):
        b = state["bank"]
        n = len(surveys)
        if n < len(COAST) - 1:
            u, v = COAST[n : n + 2]
            i = ids[v]
            col = list(b.priority[i]).index(ids[u]) + 3
            raw = b.words(i)[state["start"][i] :]
            if any(int(x) == 8 * tag + col for x in raw):
                w = ids[M["W"]]
                clock_word = list(b.priority[w]).index(ids[M["H"]]) + 3
                wbook = b.words(w)[state["start"][w] :]
                date = sum(int(x) % 8 == clock_word for x in wbook)
                # While the live application is in this callback, the copied
                # purchase must call the unwrapped native backend.
                DRV["native"] = native
                BASE["FORK"] = fork
                try:
                    blank = LAB["survey"](b, ids, None, 0, date)
                    buyers = {
                        str(x): LAB["survey"](b, ids, x, 192, date) for x in (u, v)
                    }
                finally:
                    DRV["native"] = instrument
                    BASE["FORK"] = capture
                watched = list(blank["words"])
                hands = {key: int(b.hand[ids[int(key)]]) for key in watched}
                surveys.append(
                    dict(
                        date=date,
                        receipt=raw.tobytes().hex(),
                        wbook=wbook.tobytes().hex(),
                        hands=hands,
                        blank=blank,
                        buyers=buyers,
                    )
                )
        return advance(*args)

    def instrument():
        return SimpleNamespace(advance=step)

    BASE["FORK"] = capture
    DRV["native"] = instrument
    try:
        yield surveys
        assert len(surveys) == len(COAST) - 1
    finally:
        BASE["FORK"] = fork
        DRV["native"] = native


def campaign(width):
    rows = {}
    for sense in (-1, 1):
        for src, tag in (("direct", 1), ("mirror", 3)):
            opened, ids = BASE["cut"](width, sense, src)
            with survey_receipts(ids, tag) as result:
                trial = M["shot"](opened, ids, "clock")
            assert json.loads(json.dumps(trial)) == LAB["OLD"][f"{sense}/{src}/clock"]
            rows[f"{width}/{sense}/{src}"] = result
            print(width, sense, src, flush=True)
    return rows


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {**campaign(8), **campaign(9)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "crossings.json.gz"
    if sys.argv[1:] and not p.exists():
        p.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
