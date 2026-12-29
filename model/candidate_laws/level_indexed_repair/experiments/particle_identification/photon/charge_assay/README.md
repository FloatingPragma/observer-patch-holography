# What charge can the optical flight carry on a compact meter?

Observer 160 recorded 30 arrivals and 42 misses in 72 funded angular exposures from source 1940. Forty-eight working contacts around the full set of flown sites allow **8,946 independent candidate stock coefficients** across both lanes. On the prepared complete Level 202 chart, every conserved, grounded, additive stock-and-door charge supported there is identically zero, for **every abelian charge group**. The same test permits a nonzero conserved charge on a separate 36-register standard where observers actually reported 0, +1 and −1. This establishes where the optical measurement is insensitive. Inferring electrical neutrality would require an independently calibrated electric coupling on the flight. [Original angular receipts](../angular_aperture/README.md) · [Charge calibration](../../charge/README.md)

## Two work measurements on that flight

In 72 new simulated exposures a scientist tried the next payable task at each of the six shutter stations and at 160, each on its own copy of the settled apparatus. Every failed attempt cost a further grant before retrying. The successful payment has both a payer entry and the payee's matching receipt. The opening, two circulation senses, six source sectors and original issued words agree with the angular archive. Each mounting compares the actual flight to its blank and one direct deposit at the eventual terminal. Actual science jobs use the same 1940 grant and first payment to 2035. Two physical collars give identical books. [Plan](PLAN.md) · [504 paid task records](jobs.json.gz) · [Native acquisition](acquire.py)

| Science exposure | Work saved at six shutters versus the matched blank | Work saved at 160 | Difference in fresh task payees versus direct placement |
| --- | --- | ---: | --- |
| All shutters closed | One at the selected shutter only | 0 | None |
| All shutters open | Zero at every shutter | 1 | Only the selected shutter now pays its next neighbour |

A closed, empty shutter or receiver 160 needs two grants for its first task in the blank. An open shutter starts with one resident and needs one. The shutters in sector order are 1943, 1992, 2011, 2030, 2019 and 1930. Subtracting odd-sector shutter savings from even-sector savings gives +1 or −1 on actual stopped releases, and zero when the pulse reaches 160. A direct deposit reproduces all seven prices on every mounting. With the shutters open, the choice of payee on the shutter's next task distinguishes which branch forwarded the travelling increment even at identical work savings. This is a sign assigned to real paid work by the stated grouping. Its location and the locally retained passage record are measured separately. The earlier two-receiver gain calibration measures boundary losses on a different ring. [Two-receiver calibration](../static_response/target_work/balanced_sources/TWO_RECEIVERS.md)

## Why the compact charge result covers every gain and sign

For an additive, site-local function of stocks and ready doors conserved at every ordinary half-service on all admitted preparations, write the extra stock coefficient as $q_u$ after subtracting the common collector coefficient. The classification requires $3q_u=\sum_{v\sim u}q_v$. A payment to $v$ advances the sender's door term by $q_u-q_v$. A compact meter sets all exterior stock coefficients to zero. A working station just outside the instrument still supplies its harmonic equation. Each collector has zero grounded coefficient and supplies no equation. [Classification and hypotheses](../../charge/CLASSIFICATION.md)

Both halves of every angular payment agree with the reference side recurrence. The 72 funded runs visit 54 distinct registers. Six additional dark runs close on the receiver's clock. We include **both** register lanes of all the visited homes, then enlarge along working contacts. The largest instrument has 312 exterior working equations and 32 adjacent collector registers. Its equations are obtained from the physical geometry of the complete sphere. No arbitrary edge is identified as a collector.

| Added radius in working contacts | Candidate coefficients | Coefficients left after exterior zeroes propagate |
| ---: | ---: | ---: |
| 0 | 108 | 0 |
| 8 | 668 | 0 |
| 16 | 1,584 | 0 |
| 32 | 4,582 | 0 |
| 48 | 8,946 | 2,012 |

Whenever a known-zero working station has only one neighbour of unknown weight, its equation forces that weight to zero. At the largest radius, eliminate a further 2,010 unknowns by integer row additions and pivots equal to +1 or −1. Every remaining two-row determinant annihilates *both* surviving group elements, by the two-by-two adjugate identity. The determinants have greatest common divisor one, so an integer combination annihilates them with coefficient one. Back-substitution forces the whole solution to zero. A separate elimination modulo three gives the same null result in that group. [Integer certificate](conservation.py) · [Independent charge and payment reader](read.py)

As a sensitivity check, the identical integer procedure applied to the public 36-site standard leaves a single value $a$ obeying $3a=0$, allowing every element of order dividing three. The modulo-three calculation reconstructs all 18 positive and 18 negative coefficients up to common orientation and repeats on the opposite lane. The 85-station paid door assays on the original lane report 0, +1 and −1 under both payer priorities and both recorded delays. No assay assigning a zero gain at every station could pass that comparison.

**Physical scope.** A meter that assigns a common charge to all stock units can still respond to any grant. Grounding subtracts that background. A meter that distinguishes this release by a nontrivial local stock charge must extend beyond the tested collar, use separately valued boundaries, or leave the stated additive class or conservation assumptions. The paid shutter contrast exemplifies separately valued terminals. Measurements of a radiative field and its coupling to independently prepared charged matter remain open.

Run `python3 -IBS read.py` to verify the recorded prices, geometry, integer implications and ternary control. Run `python3 -IB acquire.py` in the simulator environment to repeat the seven-task experiment.
