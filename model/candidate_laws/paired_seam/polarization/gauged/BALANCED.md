# Can the two signs separate without a charge left at home?

Observer 0 removes one fermion from each of four different components
at once. The removed word is neutral. All compensating charges can
move. At the first receiver the two kinds of deficit differ on every
tested sphere. This excludes a rigid packet that gives identical
deficits in the four channels. A composite with internal motion
remains possible.

Use the [calculation](balanced.py) in the [same report](__main__.py)
as the [held-reference experiment](MOTION.md). The entry for each
level gives the wiring digest, preparation, clock, predicted counts,
sector thresholds and errors. Run it from the repository root.

~~~sh
python -m model.candidate_laws.paired_seam.polarization.gauged
~~~

## 1 · Which part of the Phase Ledger carrier enters

The five charges of [Phase Ledger's exterior register](../../../phase_ledger/law.py)
are $(1,1,1,0,-3)$ in thirds. In the [Paired Seam electric assignment](README.md#1--what-the-link-carries)
the charged weak slot comes first within its doublet and the
**missing** occupations have those charges after permutation.
The [test](test_balanced.py) checks this correspondence for all 32
words. Bits 0, 1, 2 and 4 of Phase Ledger form mask 23 of charge zero. This
word lies outside the seven primary stocks. The comparison uses the
five charge labels. Paired Seam supplies Wilson transport, adds parity,
uses its own interaction and gives each occupied mode its own
spin slot. Phase Ledger uses different settling and transport.
The map of charges alone gives no transfer of either dynamics
or the proposed bulk decoding.

Use the [zero-curl preparation](MOTION.md#1--how-the-observers-prepare-the-field)
and the 16,384 matched ramp gates. During this release choose
$\kappa=10^{-5}$ and $\beta=128$ for the [cyclic price](README.md).
The larger low band requires different prices from the first
experiment. These settings were chosen to resolve the comparison
on all four spheres. They apply only to this cyclic link law.

## 2a · What the receivers compare

At 0 choose one of the two spins and one of the two $Y$ parities
independently and uniformly in each active component. Use the
product of the four annihilators as a single success operator $J$.
Use $\sqrt{I-J^\dagger J}$ on failure and retain both records.
The even product preserves Gauss. The controller takes a neutral
word and supplies the work. No charged register stays behind.
The controller needs to distinguish success from failure without
measuring which of the four removals would have failed first.

In the flat representation the prepared sea factorizes across
components. For each kinetic line in a component the ramp leaves
one occupied parity combination. Averaging the launch choices
therefore gives success $1/2$ per component and $1/16$ jointly.
The successful deficit of each component against the undisturbed
ramp follows its own [free kernel](flight.py) before accounting
for the electric correction. The unmeasured reference in this
subtraction is a second experimental batch.

Use the same receiver rule as in [the first test](MOTION.md).
Each row shows the predicted difference between the deficit in
one specified colour and that in the charged weak component after
80 local gates. Calibrations and error bounds are common across
the four levels. The predicted means below precede sampling.

| Level | First home | Colour minus weak | Second home | Colour minus weak |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 16 | −0.08964 to −0.08727 | 12 | 0.00817 to 0.01001 |
| 2 | 64 | 0.05837 to 0.06126 | 48 | −0.03950 to −0.03786 |
| 3 | 256 | −0.12848 to −0.12412 | 192 | 0.05310 to 0.05685 |
| 4 | 1024 | −0.02640 to −0.01546 | 768 | −0.00100 to 0.00614 |

The last comparison includes zero. A second receiver can still
distinguish the weak deficit from its initial value there. For
measured differences of two deficits add the [count errors](MOTION.md)
of both. The remote observer can withhold the weak count for the
flux check. All three colour components have the same predicted
mean by permutation symmetry. The difference in the table times
three is the expected change in local matter charge in thirds.
A mean charge difference concerns an ensemble of releases. It
does not assign a position or a path to any individual object.

### Clocks and calibration without charged swaps

Supply the rising arc of the conversion clock at home 0. Use its
[local tilt](README.md#two-readings-with-no-charged-reference)
with the electric price off and uniform positive orientation.
For the opposite sign reverse the readout axis. The forecast
allows absolute errors $10^{-12}$ on the tilt and clock probabilities
at a nominal $5\,10^{-7}$ gate and on the clock at each nominal
0.1 gate. The [inversion](balanced.py) doubles each error before
enclosing the possible reports, once for the centre and once for
the reader's radius. The short gate bounds the mixing magnitude
to within 0.00076 on all four levels. The precision is an instrument
requirement. The calculation does not supply that many independent
preparations.

For the free threshold, let $b$ bound the squared kinetic spectrum.
On the calibrated wiring the reader starts at one local spin column
and applies $I-T^2/b$ 384 times, normalizing each time. For the
resulting trial vector $v$ the quotient $\|Tv\|^2/\|v\|^2$ bounds
the lowest squared kinetic eigenvalue above. No convergence assumption
is needed. The report adds $10^{-10}$ for arithmetic. Together with
the measured mixing range this bounds each free minimum without
a charged launch. Independent reconstruction of the spin transport
from observer records is still an input to replace.

## Isolation and the two neutral thresholds

Fix the ordered sign. The [flat compression and separation proof](MOTION.md#which-part-of-the-signal-is-stable)
applies to any specified list of different components with one
addition or removal each and zero total charge. For $k$ changes
the flat low subspace is the product of the $k$ single-change
spaces. It has dimension $(2n)^k$. All its frequencies above the
flat sea lie between $\sum_i m_i$ and $\sum_i\sqrt{m_i^2+b}$.
Any additional particle-hole pair costs at least 16 above the
lower end. In the nonflat sector the filled-sea loss is bounded
once for the whole field. Every indicated number change there
still costs at least its $m_i$. Thus one uses exactly the previous
separation estimate with width
$w=\sum_i(\sqrt{m_i^2+b}-m_i)$. On level 4 the four-change band
retains a separation above 0.590. The sector is invariant.
This statement applies to the prepared sign even if unrelated
sectors overlap it in energy.

For component $i$ let $p_i$ bound its ramp failure. Its distance
to the ideal launch before conditioning is at most $\sqrt{2p_i}$.
Averaging settings with their labels retained, each successful
factor has norm $1/\sqrt2$ on both preparations. After normalization
its distance to its ideal factor is at most $2\sqrt{p_i}$. This is
a comparison of the factors in the flat representation. The only
physical pulse is their neutral product. The probability outside
the product band is at most $4\sum_i p_i$ by the union bound,
including the unchanged components. The same estimate gives
distance at most $2\sqrt{\sum_i p_i}$ to the subspace by orthogonal
projection. The [return error](MOTION.md#predicting-the-withheld-count)
uses this distance. At zero electric price the other components
factor out of each receiving count. Use the individual ramp
projector error for that component. After the switch the probability
outside the interacting band stays below 0.00177 on all four
spheres for every duration.

For an independent neutral sector transfer one colour occupation
to a different colour. Both have the same link residue. Define
$\Delta_2$ as that sector's minimum above the full sea and
$\Delta_4$ for the four removals. Let $e_c,e_w$ be the free minima.
For $j=0,2,4$ let $-\eta_j\le\delta_j\le0$ denote the shift of
the corresponding minimum from the flat compression after its
common electric offset, with $\eta_j=\nu^2/d_j$. Then

$$
 \Delta_4=3e_c+e_w+\delta_4-\delta_0,\qquad
 \Delta_2=2e_c+\delta_2-\delta_0,
$$

$$
 \Delta_4-\tfrac32\Delta_2
 =e_w+\delta_4-\tfrac32\delta_2+\tfrac12\delta_0.
$$

The colour cost cancels because the two sectors use the same
kinetic operator and identical colour components. Using the joint
bound, the combination lies between **11.999 and 12.006** across
the four levels in conversion units. This interval encloses a
different cost on each sphere. The number 12 enters the model
calculation through the selected counter magnitude two and weak
port weight six. It has no laboratory calibration.

As a check, reintroduce the stationary source **at these same field
prices**. With $j=1$ the corresponding minimum costs
$e_w+\delta_1-\delta_0$. The neutral combination minus this one
lies in $[-\eta_4-3\eta_0/2,3\eta_2/2+\eta_1]$, within 0.000014
on all four spheres. This compares theorems on the same Hamiltonian
using different charge sectors. It does not assert that a short
local pulse resolves the lowest spectral line. In particular
the cancellation uses separate conservation of the component
numbers. A law changing that symmetry would need another proof.

## Control and limits

A [second calculation](test_balanced.py) cuts the level 1 contact
$0\to16$ and projects to one spin. Start at the atomic preparation,
remove the four occupied modes at 0 and turn on the retained hops.
One fermion of each component remains, giving 256 matter words
and a unique link flux for each. After eight units the probability
of a nonzero flux is 0.71735 at the chosen electric price, 0.15172
at price one and below 0.000003 at price 2,000. The sign labels
alone cannot certify separation at arbitrary price.

The two neutral thresholds use the same kinetic calibration. The
clock is local and supplied. No assumption of continuous bulk
momentum, proper time or an electron is part of the inference.
The records distinguish the two component responses on these
preparations. They leave the spin and statistics of a reconstructed
three-dimensional particle and the physical conversion of its
rest energy unresolved.
