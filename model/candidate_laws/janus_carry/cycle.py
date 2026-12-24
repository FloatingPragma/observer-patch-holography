"""Compare events in separate releases without assuming a common clock."""

from .trial import Batch, neighbours, bit


def rotations(near):
    """Extend each possible image of one directed edge in cyclic order."""
    for m, links in enumerate(near):
        for start in links:
            image = {0: m}
            queue = [(0, near[0][0])]
            image[near[0][0]] = start
            queue.append((near[0][0], 0))
            valid = True
            for h, via in queue:
                a = near[h]
                b = near[image[h]]
                shift = b.index(image[via]) - a.index(via)
                for i, k in enumerate(a):
                    y = b[(i + shift) % 3]
                    if k not in image:
                        image[k] = y
                        queue.append((k, h))
                    elif image[k] != y:
                        valid = False
                        break
                if not valid:
                    break
            if valid and len(set(image.values())) == len(near):
                yield image


def compare(book, n):
    """Use only the author's product and the extent of origin coverage."""
    seen = {j for j, _ in book[0].new}
    initial = bit(book[1].reply)
    for entry in book[1:]:
        seen.update(j for j, _ in entry.new)
        if entry.reply is not None and bit(entry.reply) != initial:
            return len(seen) < n
    return None


def placements():
    ring = (12, 17, 16, 14)
    yield 0, ring
    for image in rotations(neighbours(1)):
        yield 1 << image[0], tuple(image[h] for h in ring)


def audit():
    batch = Batch(1, 14565000)
    counts = []
    for opening, ring in placements():
        previous = []
        following = []
        for i, h in enumerate(ring):
            books = batch.run(opening, 1 << h)
            previous.append(compare(books[ring[(i + 1) % 4]], len(books)))
            following.append(compare(books[ring[i - 1]], len(books)))
        counts.append([previous, following])
    return dict(
        **batch.receipt(),
        unmarked=counts[0],
        cycles=counts[1:].count([[True] * 4, [False] * 4]),
        missing=sum(row.count(None) for pair in counts for row in pair)
    )
