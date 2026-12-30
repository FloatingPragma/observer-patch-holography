"""Read the new contacts in one experiment. No opening or preparation labels."""

M, W, K = 32674307, 32674310, 32674309
LEFT, RIGHT, B = 32676868, 32674335, 32674330


def contacts(chart, home, *stages):
    """Keep local order across purchases. Ignore the boundaries between them."""
    doors, payers = chart[home]
    for stage in stages:
        for t in bytes.fromhex(stage.get(str(home), "")):
            assert t < 6
            yield ("out", doors[t]) if t < 3 else ("in", payers[t-3])


def dated(chart, records):
    """W counts K receipts before the first M receipt, correcting intake order."""
    priority = chart[W][1]
    prior = int(priority.index(M) < priority.index(K))
    mark = issues = 0
    for direction, station in records:
        if direction == "out":
            issues += 1
        elif station == K:
            mark += 1
        elif station == M:
            return mark + prior, issues
    raise ValueError("No reply")


def stop(records):
    """Only W's prefix through its third issue or M's reply is visible."""
    issues = 0
    for direction, station in records:
        if direction == "out":
            issues += 1
            if issues == 3:
                return 2
        elif station == M:
            return max(0, issues-1)
    return None


def reports(buyer, guide):
    """Close each report on a positive event."""
    left = False
    for direction, station in buyer:
        if direction == "out":
            break
        left |= station == LEFT
    else:
        raise ValueError("Missing buyer issue")
    for direction, station in guide:
        if direction == "in":
            return int(left), int(station == B)
    raise ValueError("Missing right receipt")


def corrected(cut, resident, left, right):
    if cut == 1 and not (resident or left or right):
        return 2
    return cut


def predict(buyer, guide):
    """M and the right guide predict three outcomes without W's contacts."""
    left, right = reports(buyer, guide)
    assert any(direction == "in" for direction, _ in buyer)
    holding = 1 + sum(1 if direction == "out" else -1 for direction, _ in buyer)
    assert holding in (0, 1)
    return holding, max(0, 2-holding-left-right), (left ^ holding, right ^ holding)


def bracket(records):
    """Count M receipts strictly inside W's first two K receipts."""
    opened = False
    hits = 0
    for direction, station in records:
        if direction == "in" and station == K:
            if opened:
                return hits
            opened = True
        elif opened and direction == "in" and station == M:
            hits += 1
    raise ValueError("Unclosed interval")
