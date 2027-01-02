"""First appearances at 3070 and 2899. See FRONT_AXIS.md."""

from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("return_difference.py")))
P, Q = R["P"], R["Q"]
X, Y = 3070, 2899


def compare(state, contacts, trial):
    j, _, rows, _, _ = trial
    assert state[X][:2] == (16, 13) and state[Y][:2] == (26, 13)
    P["replay"](state.copy(), rows, contacts)
    books = R["S"]["L"]["unpack"](rows)
    signed = {u: [contacts[u][w % 8] for w in b] for u, b in books.items()}
    pred, order = P["ORIG"]["GRAPH"](signed)

    def first(u, masks):
        reports = [(k, w >> 3) for k, w in enumerate(books[u], 1) if w % 8 >= 3]
        assert [m for k, m in reports[: len(masks)]] == masks
        return u, reports[len(masks) - 1][0]

    x = first(X, [13] * (1 if not j else 3 if j in (4, 10) else 2) + [29])
    y = first(Y, [13, 29] if j else [29])

    def interval(a, b):
        future, past = {a}, {b}
        for e in order:
            if any(p in future for p in pred[e]):
                future.add(e)
        for e in reversed(order):
            if e in past:
                past.update(pred[e])
        return [e for e in order if e in future and e in past]

    xy, yx = interval(x, y), interval(y, x)
    if not j:
        # The unassisted mark returns to Y before X sees it.
        assert [u for u, k in yx if signed[u][k - 1] > 0] == [
            Y,
            2730,
            2569,
            2732,
            2901,
            3072,
            Y,
            X,
        ]
        assert signed[Y][:4] == [2730, -2730, 3072, -X]
        return
    if not (xy or yx):
        return "?"
    a, issue, b = xy or yx
    assert issue == (a[0], a[1] + 1) and pred[b][-1] == issue
    return ">" if xy else "<"


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    _, links, *_ = Q["R"]["A"]["load"]()
    plain = R["data"](Q["FILE"], P["DIGEST"])
    active = R["data"](Q["DELTA"], R["DIGEST"])
    assert len(active) == 2
    for i, (rev, muted, sites, low, pre, series) in enumerate(active):
        archives = plain[2 * i]
        assert [rev, muted, sites, low, pre] == archives[:5] and rev == bool(i)
        assert not muted and sites[-1] == 572
        contacts = {
            u: [-v for v in row] + sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        marks = dict(zip(sites, [1, 2, 4, 8, 16], strict=True))
        base = {u: (0, marks.get(u, 0), (0,) * 10) for u in links}
        for rows in [low, *pre]:
            P["replay"](base, rows, contacts)
        assert len(archives[-1]) == 136
        for _, step, tests in archives[-1]:
            state = base.copy()
            P["replay"](state, step, contacts)
            assert tests[0][0] == 0
            compare(state, contacts, tests[0])
        assert len(series) == 5 and {h for h, _, _ in series} == set(Q["PANEL"])
        for h, step, tests in series:
            state = base.copy()
            P["replay"](state, step, contacts)
            trial = [t for extra, late, t in tests if not extra and not late]
            assert [t[0] for t in trial] == [4, 6, 8, 10]
            rule = "".join(compare(state, contacts, t) for t in trial)
            assert rule == (
                ("<???" if rev else "<?<?") if h in (1350, 1852) else "<?>>"
            )
            print("reverse", rev, "donor", h, "4 6 8 10", rule)


if __name__ == "__main__":
    check()
