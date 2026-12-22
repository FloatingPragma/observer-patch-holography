"""Adapter for python -m model run folio."""

from . import candidate
from .readings import compare


def run(board, *, level, seed, observer):
    """Export each local holder's counts and, for the four examples, the comparison."""
    # Outside the four examples keep the smaller gradient and vary the stream.
    preparation = seed if seed in candidate.SEEDS else 20270714
    balances = candidate.opening(preparation, level)
    pages = candidate.settle(board, balances, seed=seed)
    delivered = candidate.deliver(board, pages, observer)
    page = delivered[observer]
    records = []
    for tab, words in enumerate(page["names"]):
        first = True
        approvals = [0] * 4
        payments = pairs = 0
        for mask, *_ in words:
            if first:
                for bit in range(4):
                    approvals[bit] += (mask >> bit) & 1
            pairs += (mask & 3) == 3
            first = mask == 15
            payments += first
        records.append(
            {
                "tab": tab,
                "opening_balance": page["accounts"][tab][0],
                "last_version": page["accounts"][tab][1],
                "attempts": len(words),
                "payments": payments,
                "double_approvals": pairs,
                "first_approvals": approvals,
            }
        )
    result = {
        "records": records,
        "preparation": preparation,
        "reports_received": len(delivered),
    }
    if level == 1 and seed in candidate.SEEDS:
        result["comparison"] = compare(board, delivered, seed)
    return result
