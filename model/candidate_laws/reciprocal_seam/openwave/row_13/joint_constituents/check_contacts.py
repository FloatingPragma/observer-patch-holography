"""Check every native bond meter by singlet identities on the sharp placements."""
from fractions import Fraction
from hashlib import shake_256
from itertools import product
import json
from pathlib import Path


def odd(left, right, preparation):
    if isinstance(left, str) or isinstance(right, str):
        return Fraction(left != right, 2)
    if preparation == "grouped":
        # Within an odd pair the swap has mean -1. All twelve cross-pair
        # swaps are equivalent and sum to zero in this six-colour singlet.
        return Fraction(1) if left // 2 == right // 2 else Fraction(1, 2)
    # The reduced density of each colour in an independent singlet is I/3.
    return Fraction(1) if left // 3 == right // 3 else Fraction(1, 3)


def meters(sites, preparation):
    return [odd(a, b, preparation) for a, b in zip(sites, sites[1:])]


def check_counts(count, label, numerator, denominator):
    offered = 65536
    raw = shake_256(('oph.breakup.odd.v1/' + label).encode()).digest(4 * (offered + 128))
    limit = 2**32 // denominator * denominator
    draws = (int.from_bytes(raw[i:i+4], 'little') for i in range(0, len(raw), 4))
    integers = [v % denominator for v in draws if v < limit][:offered]
    assert len(integers) == offered
    assert count == {'offered': offered, 'odd': sum(v < numerator for v in integers)}


def verify():
    data = json.loads(Path(__file__).with_name('breakup.json').read_bytes())
    entries = data['one_gap_material']
    expected = list(product(range(3), range(5, 8), (3, 4, 5)))
    assert [(r['lower_sites'][0], r['lower_sites'][1], r['cut']) for r in entries] == expected
    for entry in entries:
        colours = iter(range(6))
        filled = ['lower' if i in entry['lower_sites'] else next(colours) for i in range(8)]
        cut = entry['cut']
        first = filled + ['vacant'] * 2
        second = filled[:cut] + ['vacant'] + filled[cut:] + ['vacant']
        for name, read in entry['arms'].items():
            before, after = meters(first, name), meters(second, name)
            den = read['denominator']
            for key, bank in [('before', before), ('after', after)]:
                assert all(value * den == n for value, n in zip(bank, read[key], strict=True))
            assert sum(after) - sum(before) == Fraction(read['change_odd_numerator'], den)
            flux = sum(-3 if s == 'lower' else 1 for s in filled[:cut])
            assert read['change_electric_times_18'] == flux**2
            assert read['change_squared_load_contrast'] == 2
            if cut == 4:
                assert sum(after) - sum(before) == (0 if name == 'grouped' else Fraction(2, 3))
                if entry['lower_sites'] == [0, 5]:
                    for meter, key, value in [('before', 'before', before[3]),
                                             ('after_left', 'left', after[3]), ('after_right', 'right', after[4])]:
                        check_counts(read['odd_clicks'][meter], name + '/' + key, int(den*value), den)
    print('Verified all nine material bonds on 27 one-gap tours for each singlet source and all six click banks.')


if __name__ == '__main__':
    verify()
