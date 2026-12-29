"""Audit one short intake at a time, keeping meetings and unlocated events."""

from collections import Counter
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "gap_reader.py"))
PROFILE = HERE.parents[1] / "particle_identification/families/face_returns/bounded_charge"
predict = reader["predict"]
verify = reader["verify"]


def trace(books, x, i, counts):
    path = [(x, i)]
    while True:
        event = books[x].intakes[i]
        y = event.last
        if y is None or y not in books:
            counts["edge"] += 1
            break
        forecast = predict(books, x, i, y)
        j = verify(books[y], x, forecast)
        if event.reserve:
            counts["absorbed"] += 1
            counts["absorption_seen"] += j is not None
            break
        if j is None:
            counts["lost"] += 1
            break
        intake = books[y].intakes[j]
        if len(intake.tickets) == 1:
            counts["meeting"] += 1
            break
        assert len(intake.tickets) == 2
        path.append((y, j))
        x, i = y, j
    return path


def returned(books, x, i):
    """Is there a booked two-contact return through one of the paid sides?"""
    for v, n in books[x].dispatch[i]:
        if v in books:
            j = books[v].received[x][n - 1]
            if any(u == x for u, _ in books[v].dispatch[j]):
                return True
    return False


def following(books, path):
    """Check that the next issues take the entire route on actual tickets."""
    payments = []
    for (x, i), (y, j) in zip(path, path[1:]):
        if i + 1 == len(books[x].dispatch) or not books[x].dispatch[i + 1]:
            break
        v, n = books[x].dispatch[i + 1][0]
        assert v == y
        k = books[y].received[x][n - 1]
        assert k > j
        if k != j + 1:
            break
        event = books[y].intakes[k]
        credit = event.credit - len(event.tickets) + 1 + event.tickets.index((x, n))
        payments.append((y, credit))
    return payments


def inspect(books, path, counts):
    if len(path) < 2:
        return
    backed = returned(books, *path[0])
    paid = following(books, path)
    success = len(paid) == len(path) - 1
    counts["return"] += backed
    counts["paid"] += success
    counts["max_paid"] = max(counts["max_paid"], len(paid))
    x, _ = path[0]
    y, j = path[1]
    direct = x in {v for v, _ in books[y].dispatch[j]}
    forced = backed or direct or len(path) >= 3
    counts["forced"] += forced
    if forced:
        assert success
    return paid


def credits(books, path):
    return [(x, books[x].intakes[i].credit) for x, i in path]


def reach(route, near, q, radius):
    """Last consecutive step with every nonzero term inside the footprint."""
    assert q[route[0]]
    trail = Counter()
    for j, (x, y) in enumerate(zip(route, route[1:])):
        trail[x] += q[y] - q[x]
        assert (sum(trail.values()) - q[y] + q[route[0]]) % 3 == 0
        if any(a % 3 and v != y and (not radius or v not in near[y])
               for v, a in trail.items()):
            return j
    return len(route) - 1


def check(books, centre, counts, near, q):
    best = {}
    for i, t in enumerate(books[centre].intakes):
        if len(t.tickets) != 2:
            continue
        counts["starts"] += 1
        for y in books[centre].near:
            pays, tags = forecast = predict(books, centre, i, y)
            j = verify(books[y], centre, forecast)
            counts["witnesses", len(tags)] += 1
            if j is not None:
                counts["present" if pays else "absent"] += 1
                counts["blind_miss"] += pays and y == t.last
        events = trace(books, centre, i, counts)
        paid = inspect(books, events, counts)
        path = credits(books, events)
        steps = len(path) - 1
        counts["moves"] += steps > 0
        counts["longest"] = max(counts["longest"], steps)
        if steps > len(best.get("run", [])) - 1:
            best["run"] = path
        if not centre or not steps:
            continue
        route = [x for x, _ in path]
        point, wide = [reach(route, near, q, r) for r in (0, 1)]
        # Independently sum the actual paid sides at each clearing.
        for (u, j), v in zip(events, route[1:]):
            paid_sides = books[u].dispatch[j]
            assert len(paid_sides) == 2
            assert -sum(q.get(h, 0) for h, _ in paid_sides) % 3 == q[v] % 3
        assert point <= wide <= point + 2
        if wide == point + 2:
            assert route[wide] == route[point]
        counts["two"] += wide == point + 2
        counts["point_paid"] += point == steps == len(paid)
        counts["point_return"] += point == steps and returned(books, *events[0])
        counts["point"] += point == steps
        counts["wide"] += wide == steps
        counts["gain"] += wide > point
        counts["lost_sign"] += wide < steps
        for case, n in [("single", point), ("joint", wide)]:
            if n > len(best.get(case, [])) - 1:
                best[case] = path[:n + 1]
            counts[case] = max(counts[case], n)
        if wide > point:
            assert all(v in near[route[point]] or v == route[point]
                       for v in route[point + 1:wide + 1])
        layers = {centre: 0}
        queue = [centre]
        for u in queue:
            if layers[u] < wide:
                for v in near.get(u, []):
                    if v not in layers:
                        layers[v] = layers[u] + 1
                        queue.append(v)
        counts["point_range"] = max(counts["point_range"], *(layers[v] for v in route[:point + 1]))
        counts["joint_range"] = max(counts["joint_range"], *(layers[v] for v in route[:wide + 1]))
    return best


def survey():
    _, near, q, forms = run_path(str(PROFILE / "profile.py"))["study"]()
    assert forms[0] and not any(forms[v] for v in near[0])
    assert (q[3038], q[3039]) == (-1, 1)
    totals, examples = {}, {}
    for level, seed, books in reader["openings"]():
        if level == 202:
            assert all(book.near == tuple(near[h]) for h, book in books.items())
        for h in reader["sample"]["centres"](level):
            counts = totals.setdefault((level, h), Counter())
            best = check(books, h, counts, near, q)
            for tag, path in best.items():
                key = level, h, tag
                if key not in examples or len(examples[key][1]) < len(path):
                    examples[key] = seed, path
        del books
    return totals, examples


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results, examples = survey()
    for key, counts in results.items():
        print(key, dict(counts))
    for key, (seed, path) in examples.items():
        print(key, seed, path)
