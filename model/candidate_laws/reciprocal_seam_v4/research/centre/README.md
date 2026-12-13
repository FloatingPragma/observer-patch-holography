# What would an extra link price buy?

**Two units suffice to keep one weak pair within two contacts.** The holders can also read the original sign far from the release. This experiment adds a price, a credit and a way to transfer it. The [simpler pivot](../pivot/README.md) tests which readings survive without them. Neither experiment changes the registered law.

[Rule](rule.py) · [Flight](flight.py) · [Records](result.json) · [Path proof](Bounds.md) · [Lean](Bounds.lean) · [Independent integer replay](EXACT.md) · [Gauge comparison](../centre_gauge/README.md) · [Nine-site test](../centre_nine/README.md)

## Two separate prices

Keep the charged write and paid transfer of the [electric trial](../work/README.md). Each oriented link retains f² + reserve = C with both terms nonnegative. A separate balance for a proposed centre reading z modulo six is

    Σ loads² + Σ price(z) + Σ credits on singles
    price(z) = [z is odd] + [z is nonzero modulo three].

For the vacancy, three colours, two weak singles and double respectively use Y = (0,2,2,2,−3,−3,−6). In a transfer add the change of the left Y to the oriented z. The two endpoint readings are opposite. No conversion between this second balance and electric work is assumed.

A strict double–vacancy opening lowers the squared-load sum by two. It changes z by three. Starting even, one unit goes into the odd link and one remains on the endpoint selected by the existing coherent coin. The calculation uses that choice once. With odd input three units would be released. Refuse the entire opening if its electric alternatives cannot both be paid.

For a difference of one in loads, the single carries its credit and pays the change in link price. Both balances must stay nonnegative. With two singles in the same block and a credit difference of one, exchange their credits alone. Use T = (I+iS)/(1+i) for each allowed involution S and identity otherwise. The [local checks](test_ledger.py) test both exchanges and the opening. If the credit cannot be relayed, extending an adjacent pair leaves its original marked seat between the two holders. Contracting the pair restores the credit at that seat. This prevents walking away from the initial seat by these moves alone.

## Observer 0 and the distant comparison

Use fresh copies of the mounted Level 1 graph of release `20261203-electric-seams-v1`, seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Place the double at 0 and colours at 48, 52 and 56. The two outer colours contribute one electric third and two centre units toward 52. Route three thirds from 52 through 48 to 0 on the trunk in the receipt. The colours have no credit to leave. All 105 contacts are offered in their enrolled order. The first offer at 0 opens 0–4 with C = 9. Finish that list and repeat. The participants agree on a stop after a specified number of local lists. These counts supply no elapsed-time calibration.

At 16 lists, both weak holders are at least three contacts from 0 on .412842 of launches. The odd sign and that distance occur jointly on .412608. The [meter](meter.py) exchanges the labels by paid nearest contacts on the unique one- or two-edge path, leaving the credit location intact. This terminal comparison has an additional allowance of 144 per link. [Separate measurements](EXACT.md) retain the flight allowance of nine and count a blocked exchange as identity. On fresh copies measuring separation alone, [removing the weak link price](contrast.py) after the same opening gives probability .5 of separation beyond two at the first stop and .883666 at the fourth. Keeping the price gives zero by the path proof.

A separate calibration opens 0–3 **before** the repeated lists. At 16 lists the odd fractions are 1 with C = 81, .998451 with C = 9 and .518673 with only the initial squared readings available. With C = 81 reversing the launch sign gives zero and keeping a copy of the alternatives gives .5. A whole exchange can also carry the pair far. Travel alone does not identify coherent evolution.

## How much information can be dropped?

Since Y+q vanishes modulo three on every stock, (z+f) modulo three is fixed by the preparation. When it is zero, [one parity bit](minimal.py) and f suffice to recover z. An independent initial circulation would also need its calibration. The [compressed calculation](coin.py) reconstructs the one isolated pair from the two labels, its marked holder and electric links on this graph. [Two and three pairs](../centre_nine/PROJECTION.md) give explicit failures of the same compression. The [nine-site bound](../centre_nine/README.md) also excludes the original interference threshold with two openings on either surveyed layout. These are reasons to keep the extra price as a control.

Run from the repository root. Omit `--mounted` for the deposited graph.

    m=model.candidate_laws.reciprocal_seam_v4.research.centre
    .venv/bin/python -B -W error -m "$m.flight" --mounted
    .venv/bin/python -B -W error -m "$m.contrast"
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_ledger" "$m.test_exact" "$m.test_minimal"
