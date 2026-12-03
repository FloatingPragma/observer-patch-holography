The Zitterbewegung results from **interference between repair alternatives**.

Here Zitterbewegung refers to the oscillation in the Level 202 position records described below. The finite proof identifies its cause and predicts what the observers record when they erase the relative phase. Its scope is the declared continuous exchange aperture on the authenticated source.

## What the observers record

The strict birth joins observers **1597149965** and **1597149967**. The later recorded weak–vacancy contact uses observers **1597149965** and **1597149962**. On each replay, two full internal swaps along the source cell's verified route $10\to0\to1$ deliver the tagged stock to the later gateway. The two spare ports are vacant in this apparatus. The partner remains at the birth seam. The source and receiver run separate hand calibrations, then compare their elapsed readings. At each stop the detecting observer records the location and a weak sign, and the original partner records its sign on the same axis. No weak sign is selected at launch. [Authenticated source and raw counts](interference-readout.json) · [Executable](interference.py)

In the original quiet service, the mixed-load write already produces two alternatives with the same weak code. At inverse write, the same vacancy read can receive both alternatives. The direct native write–inverse test gives blank-reunion probabilities $(1,1/2)$ with its two reference settings. When the apparatus retains a copy of which endpoint held the load, the probabilities are $(1/2,1/2)$. The archive identifies the quiet comparison. The continuous aperture gives the separate timed position test below. [Exact write, inverse and route-copy control](../../row_02/reservoir_phase.py)

## Why the position counts oscillate

Let $D$ be a terminal detector and $v_1,v_2$ be its two possible contributions after propagation. Its Born probability has the form

$$
\|Dv_1\|^2+\|Dv_2\|^2+2\operatorname{Re}\langle Dv_1,Dv_2\rangle.
$$

When both contributions lead to the same detector outcome without an alternative label, the cross term enters the counts. When a record distinguishes them and the observer pools over that record, the terminal probability is the sum of the first two terms. The phase evolves through the exchange generator, so the cross term takes either sign as the observer's clock advances.

For the isolated occupied–vacant gateway, write $S$ for full exchange and $H=8I+(I-S)/2$. A launch at the source excites equal even and odd contributions under $S$. Independent measurements of the contrast and odd-exchange terms give energies 8 and 9 in the declared apparatus units. At the source detector the two contributions sum to

$$
a_A(t)=\tfrac12(e^{-8it}+e^{-9it}),\qquad
P_A(t)=\tfrac12(1+\cos t).
$$

The peer detector records the complementary probability. Their locations oscillate at the one-unit exchange gap. The Born algebra, clock dependence, and the exact relation $e^{-i\pi H}=S$ are machine-checked. [Lean proof](RepairInterference.lean)

## Erase the phase while matching the immediate position records

Both control arms first run for $\pi/2$, when each detector has probability $1/2$. In the next booked $\pi$ slot, the apparatus either parks or executes a full swap. Both alternatives have the same immediate location probabilities and even/odd populations and preserve all three weak correlations with the original partner. The swap changes the odd contribution's sign. During a subsequent elapsed interval $u$, the home probabilities become $(1-\sin u)/2$ and $(1+\sin u)/2$. Pooling equally over the two choices gives exactly $1/2$ at every stop.

| Subsequent interval, read at both stations | Home, parked arm | Home, swap arm | Home, both arms pooled |
| ---: | ---: | ---: | ---: |
| 0 pulses | 131,357 / 262,144 | 130,801 / 262,144 | 262,158 / 524,288 |
| 3 pulses | 0 / 262,144 | 262,144 / 262,144 | 262,144 / 524,288 |
| 9 pulses | 262,144 / 262,144 | 0 / 262,144 | 262,144 / 524,288 |

The rate inferred from the terminal location counts and the separately decoded clock records is **1.00045** radians per exposure unit, with a 99% interval of **[0.98429, 1.01661]** on the booked clock menu. The separate contrast and parity measurements predict 1. The phase-erased pool keeps the weak tag and loses the oscillation.

## Check the original two-cell aperture

Opening both birth cells' internal seams and their shared gateway gives the earlier formation-initiated separation signal. Each distinct exchange energy contributes a vector of amplitudes to the linked-port detector. The diagonal probabilities sum to **0.833325317234**, independent of delay. Direct propagation and the sum of the between-energy cross terms reproduce every reported delay. Keeping an energy-sector label before pooling removes the variation and preserves the sector populations. A finite uniform cycle of 18 supplied phase settings gives the same result for every recorded location bin. An independent sparse wedge calculation reproduces the result.

That proves the interference mechanism for the measured oscillations in these apertures. An electron identification would require an independently calibrated relativistic energy gap on the same tagged excitation and a position detector sensitive to both contributions. The $mc^2/\hbar$ rest-phase comparison remains a separate observable in the [Row 3 filing audit](../CLAUSE_AUDIT.md).

The [same comparison on the LDC's receiver-tagged lepton candidate](LEPTON_CANDIDATE.md) gives an interference signal on its open 552-port guide and a single line when one chamber seam is isolated.

## Replay

From the RER root in the project Python environment:

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.exchange_clock.interference
```

Add `--material /path/to/material --ports /path/to/ports.u8` to verify both native bookings and the port map against the full Level 202 archive. From `Lean/`, check the proof with:

```sh
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_03/exchange_clock/RepairInterference.lean
```
