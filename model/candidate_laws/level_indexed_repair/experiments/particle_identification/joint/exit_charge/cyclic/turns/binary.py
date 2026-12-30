"""Two disjoint decoders. They get issue vs receipt only, with no pilot books."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "selection.py"))["PARENT"]
AFTER = run_path(str(HERE / "read.py"))["AFTER"]


def bits(page):
    return "".join("x" if b < 3 else "o" for b in bytes.fromhex(page))


def calibrate():
    """Concatenate the earlier isolated launches at the enrolled five openings."""
    data = OLD["load"](OLD["PARTICLES"] / "charge/buried_target/books.json.gz")
    doors, rooted, step, _ = OLD["calibration"](data)
    index = {x: j for j, x in enumerate(OLD["PRIOR"]["OPENINGS"])}
    start, = (x for x in rooted if all(doors[i][x[i]-1] == i+6 for i in range(6)))
    openings = {0: start}
    codes = {}
    for i in range(5):
        for c in ("A", "B", "end"):
            x = openings[i]
            rows = {k: "" for k in (1, 2, 3)}

            def launch(t):
                nonlocal x
                page = data["cases"][f"-1/{t}"][index[x]]
                for k in rows:
                    rows[k] += bits(page[k])
                x = step[x, t]

            if c != "A":
                before = x
                for d in ("301542" if c == "B" else "012345"):
                    launch(int(d))
                assert x == before
            if c != "end":
                for _ in rooted:
                    launch(2 if c == "A" else 5)
                    if all(doors[j][x[j]-1] == j+6 for j in (0, 1, 3)):
                        break
                else:
                    raise AssertionError("Missing stopped word")
                assert openings.setdefault(AFTER[c][i], x) == x
            codes[i, c] = rows
    assert len(set(openings.values())) == 5
    return codes


def options(code, i, k):
    """The leading command can be silent at worker 1. Include the next one."""
    out = []
    for c in "AB":
        j = AFTER[c][i]
        if code[i, c][k]:
            out.append((code[i, c][k], c, j))
        else:
            assert k == 1 and c == "A" and i in (1, 3)
            out.extend((code[j, d][k], c+d, AFTER[d][j]) for d in "AB")
    assert all(t and sum(t.startswith(u) for u, _, _ in out) == 1 for t, _, _ in out)
    width = 5 if k == 1 else 1
    assert len({t[:width] for t, _, _ in out}) == len(out)
    return out


def closing(code, i, k):
    out = {}
    for w in ("", "A") if not code[i, "A"][k] else ("",):
        j = AFTER["A"][i] if w else i
        row = code[j, "end"]
        assert len(row[k]) == len(row[3]) == 5
        signal = (row[k], row[3][0] if k == 1 else None)
        assert signal not in out
        out[signal] = w
    return out


def read(code, k, row, last_bit=None):
    """Only this finished binary row and, for worker 1, one closing bit."""
    head = "".join(code[j, "A"][k] for j in (0, 1, 2))
    assert row.startswith(head) and len(row) >= len(head)+5
    i, pos, answer = 4, len(head), []
    while pos < len(row)-5:
        (block, w, i), = (step for step in options(code, i, k) if row.startswith(step[0], pos))
        pos += len(block)
        answer.append(w)
    return "".join(answer) + closing(code, i, k)[row[pos:], last_bit]


def main():
    code = calibrate()
    for i in range(5):
        for k in (1, 2):
            options(code, i, k)
            closing(code, i, k)
    # From opening 1, silence then closure cannot be distinguished by worker 1 alone.
    assert code[1, "end"][1] == code[2, "end"][1] and not code[1, "A"][1]
    total = 0
    for name in ("opposite", "returns"):
        data = json.loads(gzip.decompress((HERE / f"{name}.json.gz").read_bytes()))
        workers = data["mount"]["layout"][0][0]
        if name == "opposite":
            shots = data["offsets"]["00"]
            assert bits(shots["AAA"]["books"]["65"]) == bits(shots["AAAA"]["books"]["65"])
            assert bits(shots["AAA"]["books"]["67"])[-5] != bits(shots["AAAA"]["books"]["67"])[-5]
        for shots in data["offsets"].values():
            for word, trial in shots.items():
                pages = [bits(trial["books"][str(v)]) for v in workers[1:4]]
                solo = read(code, 2, pages[1])
                pair = read(code, 1, pages[0], pages[2][-5])
                assert solo == pair == word
                total += 1
    print(total, "words read independently by a single worker and a pair.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
