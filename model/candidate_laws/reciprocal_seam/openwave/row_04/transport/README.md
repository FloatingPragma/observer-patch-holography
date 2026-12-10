# Row 04 · What repeats when the charged single is serviced, moved and exposed

**The charged single stays whole under the three evolutions examined here: the completed primary service, the booked full exchange and the continuous contrast and exchange generator. What differs is where observers read it.** The port generator `H_p` of the [specification](../../../SPEC.md#material-repair-and-booked-measurements) is not run on the single in this record. A completed primary service leaves it at its address. A booked full exchange carries it whole to the address the booking names. Under the continuous contrast and exchange generator, commissioned beside the registered services, exactly one owner records it at every exposure and the address is distributed. The same completed service removes a double beside a vacancy with certainty. [Census](census.py) · [Receipt](transport.json) · [Complete local state](../full_local_state/README.md) · [Charge at the address](../addressed_charge/README.md)

## Observers and readings

- **Owners.** Each owner reads its own stock by the joint reading of load and charge. Load one with charge −e names one stock line, the charged single.
- **Bookings.** An exchange is a booked event on a named seam. The address of the single after a sequence of receipts is read from those bookings.
- **Order, no duration.** A word is a sequence of completed receipts. The exposure of the continuous generator is its dwell parameter. Neither is an elapsed time on a calibrated clock.

## What the owners record

| Evolution | Standing | Record | Domain |
| --- | --- | --- | --- |
| Completed primary service | Registered | A load-one stock repeats beside every peer. A vacancy beside a double repeats with probability 0, and so does a double beside a vacancy. | All 49 ordered stock pairs |
| Booked full exchange | Registered | The stock is whole at the peer's address. The flux of the seam changes by the charge moved. The inverse restores stocks and flux. | 49 pairs, three incoming flux words, 42 pairs of unlike stocks |
| Words of services and exchanges | Registered | In every branch the single is at the address its bookings name, and continuity holds at every owner. | Three owners on a path: 147 placements times 341 words of at most four letters, 50,127 runs |
| Exposure to the continuous generator | Commissioned beside the registered services | Every stock count is conserved. Exactly one owner records the single at every exposure. | All 343 stock words of the path, one seam, the closed twelve-port cell |

Of the 50,127 runs, 27,244 move the single, 928 contain a strict write and 316 include a service on a collar that an earlier strict write of the same run marked. The registered comparison takes no collar input, so those 316 runs test it alone.

### The control in one run

Three owners on a path hold a double, the charged single and a vacancy. One booked exchange moves the single to the far owner, which puts the vacancy beside the double. One completed service of that seam follows.

| Reading after the word | Probability |
| --- | ---: |
| The single at its booked address | 1 |
| A double at any owner | 0 |
| A vacancy at any owner | 0 |
| Two charged singles recorded | 1 |
| The second charged single at the first owner, at the middle owner | 1/2, 1/2 |
| With the service withheld: the double at its owner | 1 |

The total charge is −2e before and after.

### Exposure

The generator is $H=\sum_{\text{seams}}\left[\kappa (n_a-n_b)^2+\frac{1}{2}(I-S)\right]$ with $\kappa=8$, $n$ the load and $S$ the exchange of the whole stocks at the two ends.

| Reading | Value |
| --- | --- |
| Commutator of $2H$ with each of the seven stock counts, on all 343 stock words of the path | 0, in integer arithmetic |
| One seam, single beside a vacancy: probability of the home reading | $\cos^2(t/2)$: 0 at exposure $\pi$, 1 at $2\pi$ |
| Closed twelve-port cell, single among eleven vacancies: home reading at exposure $\pi$ | 0.328282 |
| The same cell on the grid of exposures 0.01 to 200: lowest home reading, long-exposure mean | 0.000000, 11/36 |
| Probability that exactly one owner records the single, at every exposure | 1 |

## Statement and proof

**Words.** Let the single be heralded at an owner. Let a word consist of completed primary services, booked full exchanges and source-free field steps. Follow the bookings: an exchange on a seam at the single's current address moves the address to the other end. Then the joint reading of load one and charge −e is certain at the booked address, and the local stock state there is the one the herald left, jointly with every reference the observers kept.

1. A service on a seam away from the address acts on other owners. Supports of independent services are disjoint.
2. A service on a seam at the address enables no strict descent and returns the complete local state ([charge at the address](../addressed_charge/README.md), [complete local state](../full_local_state/README.md)).
3. A booked exchange on a seam at the address is the exchange of the two stock registers together with the flux change of its seam. It carries the state of the register at one end, with all its correlations, to the other end.
4. A field step writes no stock.

Induction over the word gives the statement. The census checks it in exact arithmetic for every word of at most four services and exchanges on three owners.

**Exposure.** The exchange term permutes whole stocks and the contrast term is diagonal in the stock words, so $H$ commutes with the count of every stock line. In a sector with one charged single, the readings "the single is at owner $a$" exclude one another and their probabilities sum to one. Every record therefore shows one whole unit at one owner. The owner who records it holds the stock line the herald left.

## What this decides

- **What holds.** Under the completed primary service and the field step the complete local state repeats at the address. Under booked exchanges it repeats at the booked address. Under the continuous generator the count of charged singles repeats and each record shows the single whole at one owner.
- **What fits.** The three items of the test form are on record for the home reading. A state in which the reading does not repeat: the double beside a vacancy, under the same service. A changed rule that keeps alphabet, routing and symmetry: an exchange in the place of the quiet service, with acceptance 0 at the home owner, and the half exchange of the [complete local state record](../full_local_state/README.md), with acceptance 1/2. The outcome that would count against the claim is a branch with another stock at the booked address. On words of services and exchanges the census cannot return it: a service returns every pair that holds a load-one stock, and an exchange moves the stock and the booked address together. That check confirms the bookkeeping of the census and is no test of the law.
- **Not yet shown.**
  1. An elapsed lifetime on a calibrated clock.
  2. Which evolution a filing names as the free evolution of the candidate. Under the continuous generator the home reading repeats with probability $\cos^2(t/2)$ on one seam. Persistence at an address holds for the completed primary service, and with the booked address for exchanges. Persistence of the whole unit holds under all three.
  3. The native kernel's columns on premarked and refused collars. The Collider receipt of the complete local state covers blank collars.
  4. The coherent pair as one object.
- **What would show it.**
  1. A clock calibrated on the same excitation, as the clock criterion of [row 03](../../row_03/CLAUSE_AUDIT.md) asks.
  2. The definition written into the prospective record before the run.
  3. Premarked and refused collar columns in the acquisition of the [complete local state record](../full_local_state/README.md).
  4. The pair read jointly by its two owners through the same words.

An [independent audit of 10 December 2026](../../AUDIT_20261210.md#follow-up-audit-of-row-04) read this record. It confirms the numbers and reads the expected OpenWave mark as 🚧: which inputs repeat under the service is the guard that the specification writes, readable before any run, and the double beside a vacancy is no state of the nominated single. Under the continuous generator every stock count is conserved by symmetry, the double included, so no state lacks the reading there, and the sum of the home readings over the owners is 1 by unitarity.

## The picture the criterion names

The criterion's title names Derrick's theorem, which concerns a lump of a field that keeps its shape. These records hold no field lump. Each owner records a whole stock or none. Under exposure the address is distributed over the owners of the component, and every single record still shows one whole unit at one owner. One reading separates the two pictures: closed cuts around two owners that each enclose a fraction of the unit in the same record. The conserved stock counts exclude it on this generator.

## Replay

From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.transport.census --verify
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_04/transport/test_single_transport.py
```

Services, exchanges and words are exact rational computations on the registered comparisons. The exposures are floating-point eigenvalue computations, compared within $10^{-12}$. The run takes a few seconds on one thread.
