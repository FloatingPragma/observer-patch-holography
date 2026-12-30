"""Price a silent neighbouring store on copies of one two-way clock experiment."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
RULER = HERE.parents[1]
SOURCE = 189
DUMMY = 183


def trial(condition, crossed, width, reverse):
    # Each instance has private module globals. Replace the preparation only,
    # retaining every transition and all funding conditions of the timed run.
    rig = run_path(str(RULER / "repeat.py"))
    run = rig["trial"]
    ordinary = rig["opening"]
    guide = rig["lab"]["GUIDE"]
    turn = rig["lab"]["TURN"]
    assay = turn["assay"]
    scans = {}
    proofs = {}
    old = json.loads(gzip.decompress((HERE.parent / "period.json.gz").read_bytes()))
    prefix = json.loads(gzip.decompress((HERE.parent / "early.json.gz").read_bytes()))[
        "answer"
    ]

    def opening(collar, sector, target):
        setup, arm, bank, loc = ordinary(collar, sector, target)
        assert target == 1603 and sector == 4
        assert SOURCE not in arm and DUMMY not in arm
        assert bank.stock[loc[SOURCE]] == bank.stock[loc[DUMMY]] == 0
        if crossed:
            for _ in range(2):
                bank = turn["discharge"](bank, loc, 164)
        assert rig["chart"](164)[bank.hand[loc[164]]] == (SOURCE if crossed else target)
        if condition != "vacant":
            at = SOURCE if condition == "occupied" else DUMMY
            grant = {loc[at]: 1}
            bank = guide["reserve"](bank, grant)
            guide["advance"](bank, grant)
            assert bank.stock[loc[at]] == 1
        scans["opening"] = assay(bank, loc, SOURCE)
        return setup, arm, bank, loc

    run.__globals__["opening"] = opening
    state = {}
    turns = (190, 191, 192, 560)
    phase = rig["chart"](rig["F"]).index(rig["R"])

    def checkpoint(bank, loc, pending, accepted, reports, delay):
        # Each native group of three issues from 1945 includes one payment to 1950.
        if (
            "mark" not in scans
            and bank.sent[loc[1945], rig["chart"](1945).index(1950)] == 370
        ):
            scans["mark"] = assay(bank, loc, SOURCE)
            proofs["at370"] = {
                str(u): bank.words(loc[u]).tobytes().hex() for u in (1945, 1950, SOURCE)
            }
        if crossed:
            return
        number = int(bank.sent[loc[rig["F"]], phase])
        if number not in turns or number in state:
            return
        words = {
            str(u): bank.words(i).tobytes().hex()
            for u, i in loc.items()
            if bank.debit[i] + bank.credit[i]
        }
        state[number] = words
        if number == 190:
            assert all(words[u] == raw for u, raw in prefix.items())
        else:
            assert words.keys() == state[190].keys()
            assert all(
                raw == state[190][u] + old.get(u, "") * (number - 190)
                for u, raw in words.items()
            )
        assert not bank.debit[loc[SOURCE]] and not bank.credit[loc[SOURCE]]
        assert bank.stock[loc[SOURCE]] == int(condition == "occupied")

    n = 192 if crossed else 640
    raw = run(
        n, width, reverse, reply_mark=0 if crossed else 370, checkpoint=checkpoint
    )
    assert "mark" in scans and set(state) == (set() if crossed else set(turns))
    return dict(pages=raw, bids=scans, check=proofs)


def main():
    result = {}
    for crossed in (False, True):
        for condition in ("vacant", "occupied", "sham"):
            key = f"{int(crossed)}/{condition}"
            trial0 = trial(condition, crossed, 2, False)
            for width, reverse in ((2, True), (3, False), (3, True)):
                assert trial0 == trial(condition, crossed, width, reverse)
            result[key] = trial0
            print(key, flush=True)
    data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    output = HERE / "source.json.gz"
    if sys.argv[1:]:
        with output.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(output.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for initial acquisition.")
    main()
