# Measuring the six entry gains on one continuing ring

Observers can recover the same opposite thirds measured in the [320-opening calibration](../METER.md) while keeping **one** six-station chamber running. They let every catcher spend and return work. Ticket pairs from the first 48 grants determine the six entry gains. Those gains predict the signed outward ticket total on **all 24 held grants**, with the entry station, inward tickets and changes of ready doors supplied for each prediction. No starting-door distribution enters this calibration. [Registered comparison](PLAN.md) · [Bilateral books](books.json.gz) · [Exact reader](read.py)

| Consecutive grants on the same opening | Outward crossings | Inward crossings | Use |
| --- | ---: | ---: | --- |
| 1–48, eight at each source | 84 | 36 | Fit six gains and twelve local door offsets |
| 49–72, sources interleaved | 60 | 36 | Predict the signed outward total of each release |

The ring begins with one resident at each site and six vacant catchers. One grant at a time enters at a known source. Each release runs to clearance under the ordinary repair before the next grant. The inward and outward counts come from matching the payer's issue with the payee's receipt. Each local journal orders its own payments. Repeating the campaign on physical collars of widths 10 and 14 gives identical books. The fixed exterior task signs and the initially prepared ring remain inputs. [Native acquisition](acquire.py) · [Original task calibration](../common/README.md)

### What the books determine

Let G count grants at the six sources, R payments from catchers back into the ring, and E payments out to catchers in the same interval. Give each entry at site i an unknown gain qᵢ. Allow an unknown offset bᵢ for each of its three ready doors, setting the offset on door 0 to zero there. B sums those six offsets at the named cut. Use the calibrated exterior gains Q = (1, ⅓, 1, −1, −⅓, −1). The accounting hypothesis is

$$
(G+R)\mathbin{\cdot}q+B_{\rm before}-B_{\rm after}=E\mathbin{\cdot}Q.
$$

The first 33 grants already give rank 18 for the 18 unknowns. All 48 calibration equations give the same unique solution for the six gains, (⅓, ⅓, ⅓, −⅓, −⅓, −⅓). Omitting inward tickets makes the calibration inconsistent. Crediting each inward crossing at the outward catcher's price also gives inconsistent equations, even when all 18 unknowns can be refitted. The held test predicts a weighted boundary count conditional on the observed entries and doors. It does not forecast those doors or which way a free release will turn.

### Which prediction can observers make before launch?

Given only the next source and its ring's six doors carried forward from previous grants, the six stations can predict the **first catcher** without seeing any ticket from the new release. In a second check on the same held block this predicts **24 of 24** first catchers. Reusing the original opening doors predicts 8 of 24. Source 32670721, for example, visits catchers 33358343 and 32676871 twice each in its four held launches.

Every later entry back into the ring is also observable. Supplying only those entries in their order predicts the entire sequence of outward payments on all 24 releases, without reading the eventual outward tickets or final doors. Ignoring the entries reproduces the entire sequence on 15 of 24. This later reconstruction has a different information requirement from the first-catcher forecast. [Masked first-catcher check](forecast.py)

### A paid control for the physical interpretation

Before the first grant and after every clearance, observers offered three tasks per catcher on disposable copies of that exact cut. They recorded how many additional grants it took to pay each physical door, with both tickets and their local credit dates. These tests run beside the science bank. The experiment can therefore compare the signed outward total with a change in the price of actual jobs. [73 sets of task receipts](tasks.json.gz)

On grant 2 the signed saving on the eighteen jobs was +1, while the entry gain was +⅓. On grant 3 the signed outward total was +1 and the resident count at every catcher stayed the same. Over the 24 held grants the change in the signed price of the eighteen jobs matched the signed outward ticket total **zero times**. Work can pass through a catcher already occupied by a resident. The price of its next job also depends on which door is ready. An independent field test on the same moving release is still needed to identify any of these thirds with an electric charge. [Field reversal](../field_reversal/README.md) · [Sign at a common receiver](../sign_preparation/README.md)

Run `python3 -IBS read.py` and `python3 -IBS forecast.py` to verify the books with the standard library. Run `python -IB acquire.py` in the reference simulator environment to reacquire both archives.
