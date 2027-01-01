"""Native timing controls. Keep each order and every grant amount fixed."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
from hashlib import sha256

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
C = run_path(str(HERE / "check.py"))
L = run_path(str(HERE / "local.py"))


def pilot(entry, a, ids, turn, unit, delay, reverse):
    b = A["Settlement"](a)
    cut = 96 * turn
    release = {}
    for i, dose in enumerate(entry["actions"]):
        release[96 * (i // 2) + (64 if i % 2 == 0 else 96)] = dict(
            zip(ids[2:], dose, strict=True)
        )
    u, n = unit
    if delay:
        release[cut][ids[u]] -= n
        release[cut + delay] = {ids[u]: n}
    last = 0
    for step in sorted(release):
        b.advance(limit=2 * (step - last), reverse=reverse)
        if step == cut:
            current = L["policy"](a, ids, b, 0, cut - 96, True) + L["policy"](
                a, ids, b, 1, cut - 96, True
            )
            assert current == entry["actions"][2 * turn - 1]
        d = release[step]
        b = A["reserve"](b, d)
        A["advance_reserved"](b, d, limit=0)
        last = step
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    return dict(
        words=[b.words(u).tobytes().hex() for u in ids],
        front=[b.front[i, : b.credit[u]].tolist() for i, u in enumerate(ids[:2])],
    )


def main():
    digest = sha256()
    for case, panels in zip(C["load"]("local"), C["load"]("poles"), strict=True):
        if case["side"] != 1:
            continue
        lab = C["load"]("arms" + str(case["level"]))[0]
        a, ids = A["setup"](case["level"], 1, False, False)
        assert ids == lab["ids"] == panels["ids"]
        for name, turn, u, n, limit in [("Z--", 2, 2, 4, 12), ("X-", 1, 3, 1, 14)]:
            stock = a.stock.copy()
            stock[ids] = panels["rows"][name + "0000"]["stock"]
            app = replace(a, stock=stock)
            original = case["rows"][name]
            start = 96 * turn + 15
            target = C["buyer"](lab, original, 0, 448)[1][0][start : start + 45]
            for delay in (0, limit, limit + 1):
                observed = pilot(original, app, ids, turn, (u, n), delay, False)
                assert observed == pilot(original, app, ids, turn, (u, n), delay, True)
                if delay == 0:
                    assert all(v == original[k] for k, v in observed.items())
                signal = C["buyer"](lab, observed, 0, 448)[1][0][start : start + 45]
                if delay <= limit:
                    assert signal == target
                else:
                    assert (
                        signal[1:] == target[1:] and signal[0] == 1 and target[0] == 0
                    )
                    assert sum(target[:4]) == 1 and sum(signal[:4]) == 2
                for word in observed["words"]:
                    digest.update(bytes.fromhex(word))
                print(case["level"], name, delay, "".join(map(str, signal[:8])))
    assert (
        digest.hexdigest()
        == "b2d295a24a646f40566c481cf1200b8d797c1b9d3598a7b218120cac2b8bfb28"
    )
    print(digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
