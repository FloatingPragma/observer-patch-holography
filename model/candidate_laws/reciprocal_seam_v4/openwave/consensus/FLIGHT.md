# Can the head-on pulses deliver extra work at zero net cost?

**No under the registered matching prices.** Over 60 matched records all four launches gain energy, exactly paid by switching the contacts. The free comparison also requires positive net input. This is a signed balance in generator units. The experiment supplies the switching and does not measure what powers it.

[Pulse launches and detectors](HEADON.md) · [Matching prices](../../SPEC.md#switching-contacts) · [Sign readings](flight.json) · [Calculation](flight.py) · [Independent tests](test_flight.py)

## What the participants compare

Use the same 44 holders beginning at 1557807087. Each counts continuing records since release, including waits. On fresh copies stopped at each count, the endpoints test the sign of their exchange. Sum the odd probabilities over matching M to obtain O. On other copies sum the probabilities of both endpoints occupied to obtain B. Two uppers and vacancies have zero electric price on these preparations. In generator units with g = π/4 the means are

    Registered       H(M) = 2g O
    Free comparison  H(M) = 2g (O+B).

The free comparison gives two occupied neighbours the one-body determinant phase −i. We choose its generator 2g, with no extra phase turns. Since one matching evolves by its own exponential, its price is unchanged during that visit. At its end compare the new and old matchings on separate copies of that same stop. Count the difference as signed input. Include the return to the first matching after the last visit. This closes the schedule. The outgoing pulses still differ from the incoming ones.

| Gradient | Direction | Rule | Incoming | Outgoing | Positive inputs | Returned | Net input |
|---|---|---|---:|---:|---:|---:|---:|
| π/4 | Inward | v4 | .22052 | .27538 | 7.74179 | 7.68694 | .05486 |
| π/4 | Inward | Free | .22052 | .27675 | 7.89984 | 7.84362 | .05623 |
| π/4 | Outward | v4 | .22052 | .44160 | 7.23710 | 7.01602 | .22108 |
| π/4 | Outward | Free | .22052 | .44179 | 7.23812 | 7.01685 | .22127 |
| π/6 | Inward | v4 | .12210 | .19104 | 4.76328 | 4.69433 | .06895 |
| π/6 | Inward | Free | .12210 | .18473 | 4.84215 | 4.77952 | .06263 |
| π/6 | Outward | v4 | .12210 | .20415 | 4.72993 | 4.64787 | .08206 |
| π/6 | Outward | Free | .12210 | .20431 | 4.72996 | 4.64775 | .08221 |

The first inward interaction takes .00137 less net input than its free control. The second takes .00632 more. Omitting its final switch would turn the v4 gain of .06895 into an apparent loss of .01734. Omitting the occupied-pair term from the free comparison would report .05055 instead of .06263. These figures are computed probabilities and means. The sums split positive and negative changes of ensemble means. No in-flight energy measurement is required.

## A bound valid beyond the run

Sum the differences at all switches. The terms telescope because each individual visit preserves its own price. Every matching price lies between zero and 4g. Indeed a local odd sign requires one occupied endpoint and excludes double occupancy. On either rule each term is bounded by 2g times the number of occupied endpoints. The pairs are disjoint and there are two uppers. Thus **the magnitude of the net input is at most π at every horizon**, including negative net input paid by an initially energized launch. Zero net input forces zero gain in this reading.

This bound covers neither cumulative positive inputs nor actual losses in a controller. It does not prove binding or give a bound on spatial spread. The signed balance is an implication of the declared generator and schedule. The identification of that price with the work reported by an independent physical reservoir remains open.

## Replay

The calculation checks the [Level 202 source](../local_energy/BINDING.md), manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, the original gap and adjacency comparisons and each conserved sign sum. The independent test uses direct two-site gates. Omit `--mounted` for deposited inputs.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.flight --mounted
    .venv/bin/python -B -m pytest -W error -p no:cacheprovider -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_flight.py
