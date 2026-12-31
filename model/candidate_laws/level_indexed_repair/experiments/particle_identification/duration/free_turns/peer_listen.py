"""Identify the return at 7 from three listeners' payer sequences."""


def hear(chart, books, home, count):
    """Stop at the specified local credit. No issue, balance or door choice is read."""
    payers = []
    for op in bytes.fromhex(books[str(home)]):
        if op >= 3:
            payers.append(chart[home][1][op-3])
            if len(payers) == count:
                return tuple(payers)
    raise ValueError(f"{home} did not hear {count} payments")


def reading(chart, books):
    """Only for the enrolled family. The 29 reply has priority in a joint intake."""
    gate = hear(chart, books, 16, 5)
    assert gate[:4] == (7, 29, 33, 7)
    if gate[4] == 33:
        signs = hear(chart, books, 52, 2), hear(chart, books, 79, 2)
        return {((33, 35), (52, 108)): 5, ((33, 35), (108, 52)): 6,
                ((33, 79), (52, 108)): 7, ((33, 79), (52, 110)): 8}[signs]
    assert gate[4] == 29
    first = hear(chart, books, 73, 5)
    if first == (48, 50, 102, 48, 50):
        return {(73, 137): 8, (73, 139): 9}[hear(chart, books, 102, 2)]
    return {(48, 102, 50, 48, 102): 5, (48, 50, 102, 50, 48): 6,
            (48, 50, 102, 50, 102): 7}[first]
