"""Full-sector bounds for one nonzero lateral pitch, including all depth images."""

from itertools import product

from flint import arb, ctx

from .. import box, gate


# Upper edge of the moving pass band, in hundredths per field interval.
PASS = {3: 150, 4: 110, 5: 83}
CLOCK = 16*gate.DURATION


def interaction(shape, k):
    """Field exchange and the remaining response sums on the first lateral shell."""
    grid = list(product(*map(range, shape)))
    vector, energy, green = zip(*(box.symbol(p, shape) for p in grid), strict=True)
    label = dict(zip(grid, range(len(grid)), strict=True))
    pitch = label[(1, 0, 0)]
    scatter = parallel = arb(0)
    for j, p in enumerate(grid[1:], 1):
        # q-p, so that the ordinary dot product gives the structure factor.
        shifted = [label[tuple((x-y) % n for x, y, n in zip(q, p, shape, strict=True))]
                   for q in grid]
        structure = sum(1-box.dot(d, vector[t]) for d, t in zip(vector, shifted, strict=True))
        scatter += green[j]**2*(structure+2*vector[j][3])
        parallel += green[j]*box.dot(vector[pitch], vector[shifted[pitch]])
    norm = k*sum(g*g for g in green).sqrt()
    images = [energy[label[(1, 0, z)]] for z in range(1, shape[2])]
    return (energy[pitch], vector[pitch][3], k*green[pitch], k*parallel,
            norm, k**2*scatter, images)


def speeds(side):
    """Two field frequencies and the leading long-wave relation, on one clock."""
    x = 2*arb.pi()/side
    f = 4*(1-x.cos())
    acoustic = 3-(9-f).sqrt()
    return dict(transverse=2*(f.sqrt()/6).asin(),
                mixed=4*((2*acoustic/3).sqrt()/4).asin(),
                linear=x*arb(2).sqrt()/3)


def bounds(side, pad=box.PRICE_PAD):
    if side not in PASS:
        raise ValueError("Check the first shell and the filter margins for this size")
    with ctx.workprec(192):
        shape = (side,)*3
        price = arb(9)/box.PHASE_DENOMINATOR+arb(0, pad)
        base = box.enclose(shape, price)
        if base["weight"] is None:
            raise ArithmeticError("Rest sector unresolved")
        shell = interaction(shape, price/side**3)
        return compare(side, base, *shell)


def compare(side, base, energy, even, g, parallel, norm, scatter, images):
    a, m = base["neutral_trial"], base["linear"]
    d, rest = base["free_min"], base["correction"]
    trial = energy+a+parallel
    coupling = 2*g*(1+even*even).sqrt()
    top = trial+4*m+3*g+coupling
    if not (a+parallel < base["ceiling"] and top < 2*d
            and all(top < value for value in images)):
        raise ArithmeticError("Cannot isolate the moving group")

    # One determinant in the moving shell. Separate doubles that remove
    # the original excitation from those retaining it.
    extra = 2*norm/(energy+2*d-trial).sqrt()
    loss = (rest.sqrt()+extra)**2+8*scatter/(2*d-trial)
    # Electron with two zero orbitals versus vacancy with all four occupied.
    off = coupling+2*loss
    drop = g+4*loss+off**2/(2*m+2*g+3*loss)
    bottom = trial-drop
    lo, hi = bottom-a, top-a+2*rest
    outside = [2*d-a, *(value-a for value in images)]
    floor = arb(1)/2
    ceiling = arb(PASS[side])/100
    guard = arb(gate.GUARD.numerator)/gate.GUARD.denominator
    if not (lo > floor+guard and hi < ceiling-guard
            and all(value > ceiling+guard for value in outside)):
        raise ArithmeticError("Depth image or higher transition near the pass band")

    # Free trial determinant, then the actual neutral preparation.
    overlap = (2*d-trial-g)/(2*d-bottom)
    neutral_error = 2*rest/(2*d-a)+(rest/(2*m))**2
    amp = ((1+even)/2*(1-neutral_error)*overlap).sqrt()-neutral_error.sqrt()
    if not (0 < overlap < 1 and amp > 0):
        raise ArithmeticError("No visible moving weight proved")
    weight = amp**2/side
    minimum = lo-base["gap_high"]
    maximum = hi-base["gap_low"]
    if not (0 < minimum < maximum < arb.pi()/2):
        raise ArithmeticError("Choose a shorter comparison")
    # Coherently undo the two band filters. Use the same tail bound for both.
    gate.instrument((side,)*3, base)
    bins = int(gate.GUARD*CLOCK*7/44)
    tail = arb(1)/(2*(bins-1))
    contrast = base["weight"]/side*weight*(2*arb.pi()/side).sin()*minimum.sin()
    direction = contrast-4*tail
    square_low = lo**2-base["gap_high"]**2
    square_high = hi**2-base["gap_low"]**2
    tests = speeds(side)
    tests["bare"] = energy
    differences = {name: square_low-speed**2 for name, speed in tests.items()}
    return dict(side=side, free=energy, projection=parallel, exchange=g, coupling=coupling,
                trial=trial, determinant_loss=loss, total_drop=drop, upper=top,
                work=(lo, hi), image_floors=outside, weight=weight,
                signed_return=direction, at_zero_max=4*tail, waves=tests,
                squared=(square_low, square_high), residual_min=differences)


if __name__ == "__main__":
    for length in PASS:
        print(bounds(length))
