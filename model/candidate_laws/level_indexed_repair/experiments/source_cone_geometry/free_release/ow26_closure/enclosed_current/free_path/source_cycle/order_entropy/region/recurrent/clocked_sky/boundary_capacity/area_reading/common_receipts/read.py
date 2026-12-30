"""Recover the earlier four private door entries using only observer 0's query word."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PLAN = run_path(str(HERE / "forecast.py"))
GEOMETRY = run_path(str(HERE.parent / "survey_geometry/read.py"))
SITES = PLAN["SITES"]


def previous_doors(word, panel):
    """Stop on 0's third receipt. Only the centre's own signed entries are input."""
    assert word and word[0] < 3
    last = {0: (word[0]-1) % 3}
    attempts = Counter()
    for op in word:
        if op < 3:
            peer = panel["doors"]["0"][op]
            attempts[peer] += 1
        else:
            peer = panel["incoming"]["0"][op-3]
            assert peer not in last and 1 <= attempts[peer] <= 3
            reverse_port = panel["doors"][str(peer)].index(0)
            last[peer] = (reverse_port-attempts[peer]) % 3
            if len(last) == len(SITES):
                return tuple(last[u] for u in SITES)
    return None


def read_book(book):
    return json.loads(gzip.decompress(book.read_bytes()))


def slices(bank):
    words = [bytes.fromhex(tape) for tape in bank["books"]]
    start = [0]*len(SITES)
    for end in bank["cuts"]:
        yield tuple(tape[a:b] for tape,a,b in zip(words,start,end,strict=True))
        start = end
    assert start == list(map(len, words))


def check_settings(panel, data, expected):
    tick_words, transient, sends = Counter(), Counter(), Counter()
    prefixes = [Counter() for _ in range(3)]
    assert len(data) == 81
    for setting, (payments, next_doors) in data.items():
        opening = tuple(map(int, setting))
        assert len(payments) == 6
        for shot in payments:
            sent, received = Counter(), Counter()
            for u in SITES:
                for op in bytes.fromhex(shot[str(u)]):
                    if op < 3:
                        v = panel["doors"][str(u)][op]
                        if v != panel["sink"]:
                            sent[u,v] += 1
                    else:
                        received[panel["incoming"][str(u)][op-3], u] += 1
            assert sent == received
        word = b"".join(bytes.fromhex(shot["0"]) for shot in payments)
        ticks = tuple(op for op in word if op >= 3)
        recovered = previous_doors(word, panel)
        if recovered is None:
            assert list(opening) != next_doors
            transient[len(ticks)] += 1
        else:
            assert tuple((v+1)%3 for v in recovered) == opening == tuple(next_doors)
            assert len(word) == 12 and len(ticks) == 3
            third = max(i for i, op in enumerate(word) if op >= 3)
            sends[sum(op < 3 for op in word[:third])] += 1
            tick_words[ticks] += 1
            for table, stop in zip(prefixes, (i for i, op in enumerate(word) if op >= 3),
                                   strict=True):
                table[word[:stop+1]] += 1
    assert sends.total() == expected["decoded"] == 54
    assert sends == {int(k): v for k,v in expected["sends_to_third_receipt"].items()}
    assert transient == {int(k): v for k,v in expected["transient_receipts"].items()}
    assert sorted(tick_words.values()) == expected["receipt_only_class_sizes"]
    assert [len(table) for table in prefixes] == [18, 42, 54]
    assert Counter(prefixes[1].values()) == {1: 30, 2: 12}


def check_drives(panel, data, warm):
    for name, instrumented in data.items():
        original = read_book(HERE.parent / f"{name}-books.json.gz")
        reference = list(GEOMETRY["routes"](panel, original))
        observed = list(GEOMETRY["routes"](panel, instrumented))
        original_words = list(slices(original))
        words = list(slices(instrumented))
        assert words[:warm] == original_words[:warm]
        n = len(reference)-warm
        assert n == {"plus": 1728, "minus": 2160}[name]
        assert len(observed) == warm + 7*n == instrumented["collector"]
        bonds = {mark: Counter() for mark in (None,0,1)}
        for i, (route, mark, truth) in enumerate(reference[warm:]):
            j = warm+7*i
            assert observed[j] == (route, mark, truth)
            assert words[j] == original_words[warm+i]
            inquiry = words[j+1:j+7]
            for offset, home in enumerate(SITES):
                tape = b"".join(cut[offset] for cut in inquiry)
                assert sum(op >= 3 for op in tape) == 3
                assert sum(op < 3 for op in tape) == (9 if home == 0 else 3)
            result = previous_doors(b"".join(cut[0] for cut in inquiry), panel)
            assert result == truth == observed[j+6][2]
            mask = GEOMETRY["bond_mask"](result, panel)
            bonds[None][mask] += 1
            if mark[0] == 33:
                bonds[mark[1]][mask] += 1
        for mark, table in bonds.items():
            _, _, triple, residual = GEOMETRY["principal_minors"](table)
            expected = {"plus": Fraction(1,5184), "minus": Fraction(4,50625)}
            assert triple == Fraction(1,9)
            assert residual == (0 if mark is None else expected[name])
        print(name, n, "complete last-door records recovered; marked bond counts",
              bonds[0].total(), bonds[1].total())


def check_controls(panel, controls, warm, expected):
    public, values = [], []
    for seq in expected["control"][0]:
        bank = controls["/".join(map(str, seq))]
        history = list(GEOMETRY["routes"](panel, bank))
        words = list(slices(bank))
        start = warm + len(seq)
        assert [r[0][0] for r in history[warm:start]] == seq
        public.append([(r[0][0] == 0, word[0], r[1] if r[1][0] == 33 else None)
                       for r, word in zip(history[:start], words[:start], strict=True)])
        values.append(previous_doors(b"".join(a[0] for a in words[start:]), panel))
        assert values[-1] == history[start-1][2] == history[-1][2]
    assert public[0] == public[1]
    assert list(map(list, values)) == expected["control"][1]
    assert values[0][1] != values[1][1] and values[0][-1] != values[1][-1]


def main():
    panel = PLAN["census"]()[0]
    warm = len(PLAN["F"]["F"]["LAB"]["WARM"])
    expected = json.loads((HERE / "forecast.json").read_text())
    data = read_book(HERE / "books.json.gz")
    check_settings(panel, data["settings"], expected)
    check_controls(panel, data["controls"], warm, expected)
    check_drives(panel, data["drives"], warm)
    print("54 recurrent phases recovered in three local ticks; all 27 transient controls identified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
