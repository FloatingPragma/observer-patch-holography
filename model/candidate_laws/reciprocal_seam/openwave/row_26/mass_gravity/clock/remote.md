# Can observers identify a weighed preparation from outside its contacts?

Yes, for these three reversible preparations. Each experimenter starts a two-site hand with one known vacancy. At the end each owner reads whether its own site is vacant. A coincidence means that both sites report vacancy on the same trial. At a reference phase of one quarter radian the two-hop apparatus predicts a coincidence probability of 0.00002749985064 when its reservoir starts vacant. With either other source preparation the coincidence probability is exactly zero. Three independently booked apparatuses distinguish the three reservoirs by which detector can click. One trial with no click is inconclusive. [Native computation and rational enclosures](remote-result.json)

This identifies which material source an observer prepared. With the previously weighed reservoir and guard contacts, the corresponding works to the common finish are +33/2, +8 and −1/2 material units. A second comparison below tests whether a single change of elapsed clock rate could account for the source signal. [Full signed-work comparison](README.md)

## Preparing and reading the hands

The controller enrolls a finite path of already verified native contacts and parks its other interactions. The path starts at the reservoir. Its last two owners carry a neutral upper single and a neutral vacancy. Both owners are outside the immediate native contacts of every candidate reservoir. The r3000 and r7904 Level 202 cuts select the same paths. Each sharp coincidence experiment is prepared separately. The added hand vacancy, reference vacancy and their commissioning are common to the arms. The original charged stock, all electric pointers and all collars agree after removing the single relocated reservoir vacancy, branch by branch in all four birth orientations. Neutral exchanges leave every pre-existing electric pointer fixed. [Archived owners, booking ranks and manifest digests](remote-result.json)

A separate, isolated neutral pair is commissioned over the same interval. Its owners are 216 and 219 at Level 2, and 1597173363 and 1597173360 at Level 202. On its two orientations the registered load and exchange terms give the exact generator

$$H_{\rm ref}= (17/2)I-\sigma_x/2.$$

Starting with the vacancy on the left, the signed left-minus-right occupation and the phase quadrature give $(\cos t,\sin t)$. To read the quadrature, park the external gate, book a quarter-turn exchange and read the right-minus-left occupation. Equal stocks on the two owners contribute zero. Independently repeated copies supply the two expectations. These marks calibrate elapsed exchange phase for the specified joint booking. The reference pair factors from the apparatus and stays insensitive to the reservoir identity. The quarter-turn readout and simultaneous controlled exposure are part of the apparatus. Identifying this phase with a stationary exterior observer’s proper time would require a further correspondence.

## A sharp detector with a zero background

Put the hand vacancy on its far site. A reservoir vacancy has to cross $d$ enrolled edges to reach the near hand site. With nearest-neighbour exchange, the shortest allowed sequence keeps the far vacancy fixed and moves the reservoir vacancy one edge closer at each step. Its amplitude coefficient is $(i/2)^d/d!$. Thus the two-vacancy coincidence first appears at order $2d$, with probability coefficient $1/[4^d(d!)^2]$. With either other reservoir prepared, the booked chamber contains only one vacancy. Conservation makes a two-site coincidence impossible at every exposure. Changing the clock rate by any factor preserves this null. [Finite conservation implication](ClockMass.lean)

| Distance to the near hand site | First probability term | Probability at reference phase ¼, nearby reservoir | Other reservoirs |
| --- | --- | --- | --- |
| Two exchanges | $t^4/64$ | [0.000027499850640, 0.000027499850641] | 0 |
| Three exchanges | $t^6/2304$ | [0.000000055465170, 0.000000055465171] | 0 |

All three Level 2 stations and two Level 202 stations use two exchanges. At Level 202 the degree-one reservoir needs three exchanges to keep both detector sites outside *every* reservoir’s immediate neighbours. The probabilities above follow from a unitary amplitude expansion to order 52 with an absolute remainder bound. They are predictions for repeatable trials. No such shots were collected in the settled archive. A click directly reports a transported vacancy under the booked couplings. [Station-by-station coincidence predictions](remote-result.json)

## Matching two readings without assuming a time unit

A second apparatus connects the first and second reservoirs to one remote two-site hand through a branched path. Both preparations have two vacancies in exactly the same sector of the same generator, including the added hand vacancy. Both hand sites lie outside both source contact sets.

On matched copies of each source, record the same phase quadrature in two preparations of the hand. The first, localized preparation gives $x$. A separate equal in-phase superposition of the two orientations gives $q$. The in-phase preparation is an additional commissioning assumption of this experiment. The sharp coincidence test above does not need it. On the registered interval $0\leq t\leq1/32$, the localized hand slope exceeds 0.9 in both sources. Observers can therefore match a reading $x$ uniquely in each arm and compare $q$ there. Any shared change of time coordinate acting alone on both reporters gives the same $q$ at equal $x$, even for a nonlinear relabelling. [Matched-hand implication](ClockMass.lean)

| Mounted sphere | Coefficient of $x^3$ in $q$ for starting reservoir 1 / 2 | $q_1-q_2$ at matched $x\simeq0.01558$ |
| --- | --- | --- |
| Level 2 | −37/48 and −1/16 | [−2.697960, −2.697959] × 10⁻⁶ |
| Level 202, both cuts | −1/16 and −37/48 | [+2.697951, +2.697953] × 10⁻⁶ |

Both arms have $x'(0)=1$ and $q'(0)=17/2$. The readings first differ at order $x^3$, with coefficient −17/24 on Level 2 and +17/24 on Level 202. The nearer reservoir changes between the two bookings while the source-energy ordering is fixed. The second source starts 17/2 energy units above the first on both levels. Swapping the two arms of the reflection-symmetric Level 2 apparatus fixes both hand owners and conjugates the entire generator to itself, giving an exact all-time null. Parking the link to the reporters factorizes them from both sources and also removes the difference. The localized and in-phase comparisons were evaluated with exact rational coefficients through order 28 and a uniform unitary derivative remainder bound. [Quadrature coefficients and finite comparisons](remote.py)

The paired records resolve a material signal that a shared lapse alone cannot produce. An additional universal timing contribution could coexist with that signal. Establishing the mass–gravity link requires a source-sensitive clock comparison with the material response removed or a finite observable theorem giving the exterior records. The present apparatus establishes remote source identity and a calibrated internal exchange phase. Its commissioned switch settings and reference pair supply neither an independently established Schwarzschild exterior nor a value of gravitational mass.

## Reproduce

From the research root with the pinned archive mounted, run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.clock.remote
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/mass_gravity/clock/ClockMass.lean)
~~~
