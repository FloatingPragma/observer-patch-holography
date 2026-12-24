"""Export one Janus observer's versioned records in registered cell numbering."""

from . import law, network


def run(board, *, level, seed, observer):
    if level not in (0, 1):
        raise ValueError("Janus v1 supports levels 0 and 1 only")
    screen, _, names = network.levels()[level]
    near = screen.across.tolist()
    expected = {
        tuple(sorted((names[h], names[j]))) for h, row in enumerate(near) for j in row
    }
    actual = {tuple(sorted((a // 12, b // 12))) for a, b in board.external}
    if board.cells != len(names) or actual != expected:
        raise ValueError("Board does not match the Janus contact atlas")
    if observer not in names:
        raise ValueError("Observer outside this sphere")
    h = names.index(observer)
    _, books, _, versions = law.run(level, law.opening(board.cells, seed))
    history = books[h]
    own, _ = history[0][h]
    records = [dict(version=k, reply=page._asdict()) for k, page in enumerate(own, 1)]
    seen = set()
    for v, book in zip(versions[h][3:], history, strict=True):
        additions = []
        for i in sorted(book.keys() - seen, key=names.__getitem__):
            replies, receipts = book[i]
            additions.append(
                dict(
                    author=names[i],
                    replies=[page._asdict() for page in replies],
                    receipts=[
                        [page._asdict() for page in prefix] for prefix in receipts
                    ],
                )
            )
        records.append(dict(version=v, new_seals=additions))
        seen.update(book)
    return dict(
        records=records,
        receipt=dict(receiver=observer, screen_home=h, last_version=versions[h][-1]),
    )
