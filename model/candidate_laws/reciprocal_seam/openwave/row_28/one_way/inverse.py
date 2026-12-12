"""Recover the vacuum rate from interval differences, hiding start time and separation."""

from decimal import Decimal as D, localcontext

from measure import PI, arrivals, need


def recover(gap, early, late, upper):
    """Positive root in (0, upper) on the expanding comoving branch."""
    if not 0 < gap < early < late:
        raise ValueError("Need a longer received interval followed by strict stretch")

    def residual(h):
        return ((h * (early - gap)).exp() * (1 - (-h * early).exp())
                - (1 - (-h * late).exp()))

    lo, hi = D(0), D(upper)
    need(residual(hi) > 0, "Upper bound too small")
    for _ in range(370):
        middle = (lo + hi) / 2
        if residual(middle) > 0:
            hi = middle
        else:
            lo = middle
    return (lo + hi) / 2


def held(h, initial, received, launch):
    # Divide the two null integrals by the first emission factor.
    remainder = 1 - (1 - (-h*received).exp()) * (
        1 - (-h * launch).exp()) / (1 - (-h*initial).exp())
    need(remainder > 0, "No further reception")
    return -remainder.ln()/h


def run():
    with localcontext() as ctx:
        ctx.prec = 300
        for rate in [D(0), D(".0001"), D(".002"),
                     *[(4*PI/(20 * D(4)**n * D("1.6309682414"))).sqrt() for n in (13, 202)]]:
            stamps = [9, 18, 27, 35, 44, 53, 61]
            epochs = arrivals(rate, stamps)
            early, late = epochs[1]-epochs[0], epochs[2]-epochs[1]
            if not rate:
                try:
                    recover(D(9), early, late, 1)
                except ValueError:
                    print("No positive root on flat equal dates")
                    continue
                raise AssertionError("A flat control was read as positive")
            inferred = recover(D(9), early, late, 1)
            need(abs(1-inferred/rate) < D("1e-30"), "Recovery failed")
            errors = [abs(held(inferred, D(9), early, D(s-9)) - (y-epochs[0]))
                      for s, y in zip(stamps[3:], epochs[3:], strict=True)]
            need(max(errors) < D("1e-90"), "Prediction failed")
            print("Recovered", format(inferred, ".12E"), "four held errors below 1e-90")
            need(abs(held(inferred, D(9), early, D(52)) - (epochs[-1]+1-epochs[0])) > D(".99"),
                 "Extra tick undetected")


if __name__ == "__main__":
    run()
