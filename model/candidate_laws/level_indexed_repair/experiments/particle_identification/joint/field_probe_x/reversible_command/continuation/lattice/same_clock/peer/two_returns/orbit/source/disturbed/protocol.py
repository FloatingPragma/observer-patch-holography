"""Funding dates on F's P count. The companion changes only the split at 22."""

SCHEDULES = dict(
    A=(23, 37), B=(25, 26, 27, 37), C=(26, 27, 28, 29, 30, 37), D=(22, 32, 37)
)
KEYS = tuple(f"{name}{n}{k}" for name in SCHEDULES for n in (3, 4) for k in range(4))
CONTROLS = ("E30", "G43", "J33", "U30", "W43")
STOPS = range(36, 40)


def grants(sites, key):
    assert key in KEYS + CONTROLS
    _, _, _, s, x, f, y = sites
    name, n, k = key[0], int(key[1]), int(key[2])
    if name in ("U", "W"):
        plan = {22: {y: 1}}
        if key == "W43":
            plan[23] = {f: 1}
        for t in range(30, 95, 8):
            for j, u in enumerate((y, y, f, f)):
                plan[t + j] = {u: 1}
    elif key in CONTROLS:
        plan = {
            "E30": {32: {y: 1}},
            "G43": {33: {f: 1}},
            "J33": {22: {y: 1}, 33: {f: 1}},
        }[key]
    else:
        plan = {j: {f: 1} for j in SCHEDULES[name]}
    plan.setdefault(22, {}).update({u: v for u, v in ((s, k), (x, n - k)) if v})
    return plan
