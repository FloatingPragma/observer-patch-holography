"""Match a transfer to the next isolated event by its two homes' reports."""

from .reader import U


def follow(t, b, y, meet, near, marks, contact, meter):
    c = near[b][y]
    l = near[c].index(b)
    for u in range(t + 1, len(contact)):
        if (u, c) in meet and meet[u, c][0] == l and not marks[u, b, y]:
            return u, c
        v = contact[u, b, y]
        if (
            marks[u, b, y]
            or marks[u, c, l]
            or v[9]
            or v[10] != U
            or min(v[8], U - v[8]) < 10
        ):
            break
        if (
            meter[u, b, y, 4]
            or meter[u, c, l, 4]
            or meter[u, b, y, 9]
            or meter[u, c, l, 9]
        ):
            break
