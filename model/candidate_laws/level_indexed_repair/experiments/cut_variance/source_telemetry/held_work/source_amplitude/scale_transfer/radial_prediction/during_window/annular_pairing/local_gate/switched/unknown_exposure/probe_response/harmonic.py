"""Exact full-turn return response of the measured outgoing contacts."""

from fractions import Fraction as Q


def potential(sites, inside, caller):
    # An absorbing 43 pays the source independently through its three doors.
    # All other interior stations continue; every exterior receiver stops.
    unknown = sorted(inside - {caller})
    index = {v: i for i, v in enumerate(unknown)}
    n = len(unknown)
    rows = []
    for home in unknown:
        row = {index[home]: Q(3), n: Q(0)}
        for v in sites[home]["near"]:
            if v == caller:
                row[n] += 1
            elif v in index:
                j = index[v]
                row[j] = row.get(j, Q(0)) - 1
        rows.append(row)
    for i in range(n):
        for j in range(i + 1, n):
            if i in rows[j]:
                factor = rows[j].pop(i) / rows[i][i]
                for k, val in rows[i].items():
                    if k > i:
                        rows[j][k] = rows[j].get(k, Q(0)) - factor * val
    out = {v: Q(int(v == caller)) for v in sites}
    for i in reversed(range(n)):
        row = rows[i]
        out[unknown[i]] = (
            row[n] - sum(a * out[unknown[k]] for k, a in row.items() if i < k < n)
        ) / row[i]
    assert all(0 <= out[h] <= 1 for h in inside)
    assert all(3 * out[h] == sum(out[v] for v in sites[h]["near"]) for h in unknown)
    rate = sum(out[v] for v in sites[caller]["near"])
    bound = sum(max(abs(out[h] - out[v]) for v in sites[h]["near"]) for h in unknown)
    return out, rate, bound
