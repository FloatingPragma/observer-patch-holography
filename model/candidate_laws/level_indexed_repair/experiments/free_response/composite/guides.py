"""Find the oriented double hexagon without inspecting an outcome."""


def layouts(contacts, origins, working):
    for w in sorted(origins):
        ring = contacts(w)
        if not all(map(working, ring)):
            continue
        for k in range(3):
            u, v, z = ring[k:] + ring[:k]
            door = contacts(u)
            x, c = (door[(door.index(w) + j) % 3] for j in (1, 2))
            if not working(x) or not working(c):
                continue
            for a in filter(working, contacts(v)):
                for b in filter(working, contacts(a)):
                    if c not in contacts(b):
                        continue
                    for n in filter(working, contacts(z)):
                        for y in filter(working, contacts(n)):
                            if x not in contacts(y):
                                continue
                            group = (w, u, v, z, x, a, b, c, n, y)
                            if len(set(group)) != 10:
                                continue
                            if all(working(j) for i in group for j in contacts(i)):
                                yield group


def guides(contacts, q, working):
    for group in layouts(contacts, q, working):
        w, x = group[0], group[4]
        if q.get(x) == 3 - q[w] and set(q).intersection(group) == {w, x}:
            yield group
