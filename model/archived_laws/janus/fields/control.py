"""A failure of closure on four scalar histories. New controlled openings, same law."""

from .collect import HERE, opening, run, net
import json


def sample(flip):
    a = list(opening(80, 321))
    for h in (5, 6, 22):
        # All three homes are three contacts from 0. Their last peers
        # are four contacts away, so no changed prefix arrives early at 0.
        high = (h == 6) == flip
        a[h] = (0, ((0, 0), (1, 0), (0, 0 if high else 8)))
    pages, books, _, clocks = run(1, a)
    other, logs, _, _ = run(1, a, 1)
    assert other == pages and logs == books

    def signs(h):
        path = []
        seen = set()
        for book in books[h][:4]:
            path.append(sum(row.w for k in set(book) - seen for row in book[k][0]))
            seen = set(book)
        return path

    return (
        pages,
        books[0][:3],
        dict(
            zero=signs(0)[:3],
            adjacent={h: signs(h)[:3] for h in (4, 3, 8)},
            next_zero=signs(0)[3],
            digest=net.digest(pages, books),
            visible_at_zero_v7=sorted(set(books[0][3]) - set(books[0][2])),
            last=clocks[0][-1],
        ),
    )


if __name__ == "__main__":
    p, a, x = sample(False)
    q, b, y = sample(True)
    changed = [(h, j) for h, j in p if p[h, j] != q[h, j]]
    assert a == b and x["zero"] == y["zero"] and x["adjacent"] == y["adjacent"]
    assert x["next_zero"] - y["next_zero"] == 2
    assert sorted(changed) == [(5, 14), (6, 24), (22, 36)]
    result = dict(changed=changed, before=x, after=y)
    (HERE / "control.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)
