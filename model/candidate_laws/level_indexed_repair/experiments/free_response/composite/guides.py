"""Find the oriented double hexagon without inspecting an outcome."""


def guides(contacts, q, working):
    for w in sorted(q):
        ring = contacts(w)
        for k in range(3):
            u, v, z = ring[k:] + ring[:k]
            door = contacts(u)
            x, c = (door[(door.index(w) + j) % 3] for j in (1, 2))
            if q.get(x) != 3 - q[w] or c in q:
                continue
            for a in contacts(v):
                for b in contacts(a):
                    if c not in contacts(b):
                        continue
                    for n in contacts(z):
                        for y in contacts(n):
                            if x not in contacts(y):
                                continue
                            group = (w, u, v, z, x, a, b, c, n, y)
                            if len(set(group)) != 10 or set(q).intersection(group) != {w, x}:
                                continue
                            if all(working(j) for i in group for j in contacts(i)):
                                yield group
