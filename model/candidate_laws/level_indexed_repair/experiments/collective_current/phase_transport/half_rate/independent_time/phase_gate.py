"""Two instructions fired by a carried clock, on a second Level 202 patch."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "phase_pair.py"))
FILE = HERE / "phase_gate.json.gz"


def acquire():
    from copy import deepcopy

    lab = P["LAB"]
    runner = run_path(str(HERE / "acquire.py"))
    mount = run_path(str(HERE.parents[4] / "openRSI/commands/mark_native.py"))["mount"]
    pay = runner["SP"]["ACQ"]["PAY"]
    rows = []
    _, _, rings, chart, sites = lab["layout"](202)
    tables = [runner["SP"]["RIG"]["TABLE"], *lab["designs"](6)]
    for j, table in enumerate(tables):
        base, nodes, _ = runner["prepare"](202, True, chart, sites, rings, "---", table)
        for pair in ("LM", "RM"):
            a, b = P["readers"](rings)[pair]
            op, at = mount(
                base.a, nodes, (b, b, a, b, a), base.a.priority[:, ::-1].copy()
            )
            first = type(base)(op)
            h = at[b]
            for setting in P["ARMED"]:
                bank = deepcopy(first)
                for u, v in lab["LAB"]["opening"](rings, setting):
                    ticket = pay(bank, at[u])
                    assert ticket and tuple(map(int, ticket[:2])) == (u, v)
                while len(bank.words(h)) < 2:
                    assert not bank.settled
                    bank.advance(limit=1, reverse=True)
                n = 7 + int(bank.words(h)[1] >= 3)
                while bank.credit[h] < n:
                    assert not bank.settled
                    bank.advance(limit=1, reverse=True)
                stop = int(bank.credit[h])
                word = bank.words(h).tobytes()
                last = int(bank.front[1, stop - 1])
                fire = last % 3 == 1 if pair == "LM" else last == 4
                # Factor the factual and opposite instruction into the same two continuations.
                probe = deepcopy(bank)
                shot = pay(probe, h)
                action = None if shot is None else list(map(int, shot))
                if shot is not None:
                    v = at[int(shot[1])]
                    before = len(bank.words(v))
                    assert len(probe.words(v)) == before + 1
                else:
                    v, before = h, len(word)
                bank.advance(reverse=True)
                probe.advance(reverse=True)
                assert bank.settled and probe.settled
                pages = {u: bank.words(i).tobytes() for u, i in at.items()}
                panel = {str(u): pages[u].hex() for u in sorted(set().union(*rings))}
                report = bank.front[1, : int(bank.credit[h])].tolist()
                cuts = [x.words(v).tobytes().hex() for x in (bank, probe)]
                rows.append(
                    [
                        j,
                        pair,
                        setting,
                        P["checksum"](pages),
                        panel,
                        report,
                        n,
                        stop,
                        word.hex(),
                        fire,
                        action,
                        before,
                        cuts,
                    ]
                )
        print(j, len(rows), flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


DIGEST = "354e4d50bc37af054106de2dfb27474499352112ccf9405ec9f561a1cba204f5"


def check():
    from gzip import decompress

    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = iter(json.loads(raw))
    _, _, rings, chart, _ = P["LAB"]["layout"](202)
    h = rings[1][3]
    for j in range(8):
        matched = {}
        for key in ("LM", "RM"):
            fired = 0
            changes = 0
            traces = {}
            for s in P["ARMED"]:
                (
                    table,
                    pair,
                    setting,
                    digest,
                    panel,
                    front,
                    n,
                    stop,
                    word,
                    fire,
                    act,
                    i,
                    cuts,
                ) = next(rows)
                assert (table, pair, setting) == (j, key, s)
                assert matched.setdefault(s, digest) == digest
                w = {int(u): bytes.fromhex(x) for u, x in panel.items()}
                f = P["free_pages"](w, rings, s)
                assert P["phase"](f, rings) == P["signs"](s)
                page = w[h]
                mark = P["front_ok"](page, front)
                traces[s] = P["prefix"](page, front, 9)
                assert n == stop == 7 + int(page[1] >= 3)
                assert page.startswith(bytes.fromhex(word))
                assert len(word) // 2 == 2 * n - 2
                assert front[stop - 1] == mark[4]
                if key == "LM":
                    base = 3 * (s[1] == "f") + (s[0] != s[1])
                    assert (mark[3], mark[4], mark[8]) == (
                        int(s[0] == "f"),
                        base,
                        base + 6,
                    )
                    assert fire == (base % 3 == 1) == (s[0] != s[1])
                else:
                    assert fire == (mark[4] == 4) == (s[2] == "f")
                fired += fire
                a, b, x, y, *_ = act
                assert a == h and chart[h][0][x] == b and chart[b][1][5 - y] == a
                assert b == (65166 if s[1] == "f" else 64786)
                quiet, send = [bytes.fromhex(z) for z in cuts]
                assert send[i] == y and send[:i] == quiet[:i]
                if quiet != send:
                    assert quiet[:i] + quiet[i : i + 2][::-1] + quiet[i + 2 :] == send
                    changes += 1
                    assert send[13 if b == 65166 else 10] == 5
                assert (quiet != send) == (j >= 4 or (j == 2 and b == 64786))
            for a in "fo":
                for b in "fo":
                    if key == "RM":
                        assert traces["f" + a + b] == traces["o" + a + b]
            assert fired == 4
            print(j, key, "visible controls", changes, "of 8")
    assert next(rows, None) is None


if __name__ == "__main__":
    P["replay"]("phase_gate.py", FILE, DIGEST, acquire, check)
