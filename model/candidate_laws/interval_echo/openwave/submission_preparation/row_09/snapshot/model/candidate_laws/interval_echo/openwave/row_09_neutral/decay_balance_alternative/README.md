# Opening a load path on the two-ended decay fork

The original Row 24 fork transfers energy from one charged core to two
receiving dimers. Each original receiving dimer has an invariant load
count. This exploratory calculation opens one continuous native load
path to a separate owner and gives its receiver both possible signs of
charge. The resulting cold stock lies almost entirely in the receiver
deficit branch. The positive local orientation read is already present
before the source wait and shows little change during flight.
[Original fork and pulse](../../row_24_decay/fork/PROTOCOL.md) ·
[Complete exploratory laws](receipt.json)

The new route uses the first lexicographic physical continuation of
either original receiving dimer, with two links to an owner outside the
fork and an equal-degree terminal pair adjacent to the incoming port.
It runs from port 0 through 10 and 20 to port 13. The separate receiver
uses the blank contact 13–19 inside its owner. The extension leaves
0–10, 10–20 and 20–13 blank, retains all eight original 32 or 33
collars, and supplies quiet collars on the other external contacts of
the active ports. The prepared exterior carries unit load. The original
source and the unused original receiver each have one load. Four loads
move on the six ports of the open component. The resulting 60 binary
words include all four local terminal outcomes: deficit, balanced
even, balanced odd and excess. Those split into 4 deficit, 32 balanced
and 24 excess words before any orientation measurement. The other
loads enter the regional complement of each reading.
[Physical route and exact native matrix](audit.py)

## The open component changes the cold reference

The intended start has one load per dimer and both transit ports
filled. Let $P$ select those 16 occupation words. Write $K=2H$ for the
twice-generator in the half-unit convention at the original contrast
strength of eight, with inactive constant energies removed. Its diagonal contains every active degree-reference
and nonzero written term. A blank seam between unequal binary loads
contributes 17 to the diagonal and $-1$ to the swapped word. Summing
absolute off-diagonal rows gives $PKP\succeq 434P$. One sharp word has
energy 361 in the same twice-generator convention, so the cold energy
$\lambda$ is at most 361. The squared off-block norm is at most 2 by
the product of the absolute row and column sums. Hence on a normalized
cold preparation $\psi$,

$$
73\|P\psi\|\le\sqrt{2}\|(I-P)\psi\|,
\qquad
\Pr(P)\le\frac{2}{5331}.
$$

This bound uses the eigen-equation projected onto the intended
occupation words. It is an exact obstruction to preparing that
occupation near unit probability as the ground of this open material.
The calculated probability is $1.6082\times10^{-11}$. A terminal
observer on the cold assembly would find a deficit with probability
0.99959915, balance with probability 0.00040085, or an excess with
probability about $9.41\times10^{-14}$. The signed alternatives are
represented by the actual occupations. The calculation leaves each
in the denominator.

## Compare the original local source pulse

The original fork's isolated source-frame swap leaves the receiver
probabilities unchanged at launch. Applied to the true open ground,
it increases the mean energy by 23.59377 native units. The earlier
isolated gap of about 2.23606 belongs to the original cold stock. The
isolated receiver pair has orientation spacing one at fixed balanced
inventory. Its odd read is a local effect of the continued experiment.
A detached daughter's energy would require an additional measurement
on the complete release.

| Read, original-start probability | Native at launch | Native at wait 16 | Closed bridge at wait 16 |
| --- | ---: | ---: | ---: |
| Balanced odd receiver | 0.000188288 | 0.000188282 | 0.000404052 |
| Balanced odd receiver and lower source | 0.000176923 | 0.000153714 | 0.000329872 |

Each cut uses its own joined ground. The higher closed-bridge
coincidence and the preflight signal prevent attribution of the
coincidence to transfer between the owners. The lower-source effect
is defined using the old independently calibrated isolated frame.
The receiver marginal and the joint read are reported separately.
For the native cold-plus-pulse input, summing the absolute off-diagonal
interference weights in the free energy basis gives a numerical
all-wait envelope of $1.61\times10^{-8}$ for the change of the remote
odd probability from launch. The other appointments and the source
coupling cut are in the receipt.

This calculation derives terminal probabilities for a proposed sharp
stock using the native local columns. It has no literal commissioning
tape and no same-event daughter energy reading. The exact cold bound
applies to this selected continuation, with its specified stock and
untuned collar costs. Other receiving materials and driven
preparations need their own cold and energy balances. The scope is a
failed exploratory open-aperture transfer on this branch.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python -B -W error -m model.candidate_laws.interval_echo.openwave.row_09_neutral.decay_balance_alternative.audit --check
```
