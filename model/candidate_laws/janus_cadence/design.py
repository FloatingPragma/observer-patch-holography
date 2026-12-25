"""Solve the local requirements over all opening signs on the given chart."""

from .readings import apply, dependencies, masks, neighbours


def signature(near, modes, opening):
    """List the slow Laplacian applied to each tested mask as one bit string."""
    return sum(apply(near, v, opening) << (len(near) * i) for i, v in enumerate(modes))


def solve(slow, fast):
    """Return one opening and a basis for all changes that preserve both rates."""
    near = neighbours(1)
    target = sum(apply(near, v) << (80 * i) for i, v in enumerate(slow))
    columns = [(h, signature(near, slow + fast, 1 << h)) for h in range(80)]
    relations = list(dependencies(columns + [(80, target)]))
    if not relations or not relations[-1] >> 80:
        raise ValueError("Incompatible clock settings")
    return relations[-1] ^ (1 << 80), relations[:-1]


def openings(slow, fast):
    first, basis = solve(slow, fast)
    choices = [first]
    for v in basis:
        choices.extend([x ^ v for x in choices])
    return choices


def minimum(slow, fast):
    choices = openings(slow, fast)
    size = min(o.bit_count() for o in choices)
    return sorted(o for o in choices if o.bit_count() == size)


def report():
    near, far = masks(0), masks(58)
    for title, modes in (("four", near[2:]), ("five", near[:2]), ("both", near)):
        chosen = minimum(modes, far)
        print(title, len(openings(modes, far)), "choices,", len(chosen),
              "minima of size", chosen[0].bit_count())
    print("Both minima:", [hex(o) for o in minimum(near, far)])


if __name__ == "__main__":
    report()
