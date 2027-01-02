"""Acquire the five delayed interventions and two free cuts on 37 blanks."""

from copy import deepcopy
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from json import dumps, loads
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[2] / "passive_run.py"))
PAY = R["LAB"]["PAY"]
U, C, P, S = 65180, 65183, 65157, 65171
FILE = HERE / "slow.json.gz"
BLANK = HERE / "blank.json.gz"


def test(start, nodes, rev, name):
    bank = deepcopy(start)
    u = nodes[U]
    offers = []
    for t in range(8):
        if t % 2 == 0 and (name == "X" or t in (0, 4)):
            marker = P if t % 4 == 0 else S
            slot = 3 + list(bank.priority[u]).index(nodes[marker])
            assert bank.words(u).tobytes().count(slot) == 6 + t // 4
            partner = S if name == "Y" and t else C
            jobs = []
            for w in U, partner:
                ticket = PAY(bank, nodes[w])
                jobs.append(list(map(int, ticket)) if ticket else None)
            offers.append(jobs)
        assert not bank.settled
        bank.advance(limit=1, reverse=rev)
    return offers, [bank.words(nodes[w]).tobytes().hex() for w in sorted(nodes)]


def acquire():
    openings = R["openings"]()
    rows = []
    for rev in (False, True):
        base, nodes, ring, shifts, _ = R["prepare"](202, rev)
        for flip in (False, True):
            for i in (1, 12, 54, 71, 84):
                amounts, doors = openings[i]
                local = [(k + j) % 3 for k, j in zip(doors, shifts, strict=True)]
                start = R["FULL"]["launch"](base, nodes, ring, amounts, local)
                table = start.a.priority
                if flip:
                    table = table[:, ::-1].copy()
                bank = type(start)(
                    replace(start.a, mask=start.a.mask * 0, sources=[], priority=table)
                )
                u = nodes[U]
                slot = 3 + list(table[u]).index(nodes[P])
                for _ in range(64):
                    assert not bank.settled
                    bank.advance(limit=1, reverse=rev)
                    if bank.words(u).tobytes().count(slot) == 6:
                        break
                else:
                    raise AssertionError("Missing P6")
                sizes = [len(bank.words(nodes[w])) for w in sorted(nodes)]
                tests = [test(bank, nodes, rev, name) for name in ("X", "Y")]
                rows.append([rev, flip, i, sizes, tests])
            print("Completed", rev, flip, flush=True)
    return dumps(rows, separators=(",", ":")).encode()


def blanks():
    """Use the original release apparatus. Keep all books up to the second cut."""

    def snapshot(bank, u, peers, rev, pay, nodes):
        bank = deepcopy(bank)
        slot = 3 + list(bank.priority[u]).index(nodes[P])
        for k in (5, 6):
            for _ in range(64):
                assert not bank.settled
                bank.advance(limit=1, reverse=rev)
                if bank.words(u).tobytes().count(slot) == k:
                    break
            else:
                raise AssertionError("Missing P intake")
            if k == 5:
                lengths = [len(bank.words(nodes[w])) for w in sorted(nodes)]
        return lengths, [bank.words(nodes[w]).tobytes().hex() for w in sorted(nodes)]

    lab = run_path(str(HERE.parent / "acquire.py"))
    raw = lab["E"]["acquire"](True, tester=snapshot, choices=lab["quiet"]())
    earlier = loads(decompress(lab["FILE"].read_bytes()))
    rows = []
    for run, prior in zip(loads(raw), earlier, strict=True):
        assert run[:-1] == prior[:-1]
        if not run[5]:
            rows.append([run[1], run[3], *run[-1]])
    assert len(rows) == 74
    return dumps(rows, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    for file, generate in ((BLANK, blanks), (FILE, acquire)):
        raw = generate()
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as handle:
                handle.write(compress(raw, mtime=0))
        assert raw == decompress(file.read_bytes())
        print(file.name, sha256(raw).hexdigest())
