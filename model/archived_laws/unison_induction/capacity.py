"""An independent obstruction read from delivered load words."""


def first_limit(log, codes, lab):
    """First unrepresentable signed link crossing on the double's route.

    Ignore all electric and detector readings. A negative unit charge
    would add a positive unit of flux on a forward crossing.
    """
    if (
        log["initial_loads"][0] != 2
        or log["initial_loads"].count(2) != 1
        or log["initial_loads"].count(0) != 1
    ):
        raise ValueError("wrong sector")
    h = 0
    j = {}
    for t, visits in enumerate(lab):
        slot = 0
        while slot < 3:
            word = int(codes[t, h, slot])
            other = int(visits[h, slot])
            if word // 27 != 2:
                raise ValueError("lost double")
            if word // 9 % 3 == 0:
                return False, t, h
            if word // 3 % 3 == 1:
                link = min(h, other), max(h, other)
                new = j.get(link, 0) + (1 if h < other else -1)
                if abs(new) > 1:
                    return True, t, h
                j[link] = new
                slot = visits[other, :3].tolist().index(h)
                h = other
            slot += 1
    raise ValueError("no terminal contact")
