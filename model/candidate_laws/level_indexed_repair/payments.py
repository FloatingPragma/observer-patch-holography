"""The scalar debit/credit primitive used by the reference and mounted instruments."""


def pay(bank, h):
    """Make exactly one funded transfer. The collector has no outgoing hand."""
    if h < 0 or h >= len(bank.stock) - 1 or bank.stock[h] <= 1:
        raise ValueError(f"Unfunded or ineligible payment from {h}")
    if getattr(bank, "actions", None) is not None:
        bank.actions.append(h)
    p = int(bank.hand[h])
    v = int(bank.near[h, p])
    bank.stock[h] -= 1
    bank.stock[v] += 1
    bank.hand[h] = (p + 1) % 3
    bank.sent[h, p] += 1
    bank.debit[h] += 1
    if v != len(bank.stock) - 1:
        bank.credit[v] += 1
    return p, v
