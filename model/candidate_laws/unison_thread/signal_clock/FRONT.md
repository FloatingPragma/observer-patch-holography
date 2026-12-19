# Which first changes follow from the transfers?

**1 · 2a · 2b. Conditional timing theorem.** For each of the three
pairs below, fix the two measured integer transfer prefixes. In the
ideal continuous Thread experiment with matched inputs and the specified
offer reversal, the first unequal closing label at **every one of the
1,920 seams** is almost surely the earliest one allowed by the ring
updates. The conditioning has [positive probability](FEASIBLE.md)
for each pair. Each pair is a separate statement.

[Full calculation](analytic.py) · [Arb enclosures](nonzero.json)
· [Unchanged transfers](currents.npz) · [First differences](arrival.json)
· [Independent matrix and path checks](test_analytic.py)

## What enters the proof

The records are the ordinary delivery on L3-1663001 and the [six
settings](view/manifest.json) and [return settings](return_view/manifest.json).
For each ordered encounter the lower endpoint's new load minus
its old load is $J$. The reverse word gives its negative.
Both observers 0 and 1279 have the same active evidence at their
respective seals. The [extraction](packet.py) verifies every comparison
on the common prefix, including the offer winner and its single reversal.
Use the measured $J$ in both arms. No signal velocity is fitted.

Join seams sharing a corner ring. Let $d$ count graph steps. For
receiving seam $e$ put

$$
 H(e)=\min_{t,f:\,\Delta J_t(f)\ne 0} [t+d(f,e)].
$$

1. The two preparations have identical first openings. The
   [field step](../../unison_loom/connection.py) uses a ring **before**
   updating links. A transfer at $t$ can change its own closing
   reading on $t$. A changed link can influence the other edges on
   its rings on the next update. Induction gives equality before
   $H$. This accounts for every recorded later transfer. A source
   introduced by a changed appointment could in principle advance the
   front. [In these three cases](corner.py) the same $H$ is obtained
   from the initial nonzero differences alone.
2. For the fixed pair of integer tables, consider the closing contrast
   at $H(e)$ as a function of the 1,920 real first pulse angles.
   The common additive errors cancel. The [pulse](../../chime/ports.py),
   ring products, adjoints, trace projections and matrix exponential
   are real analytic in these variables. The eigensolver implements
   the exponential. No choice of eigenvectors is a model parameter.
   Holding the tables fixed defines a real analytic extension over
   all angle vectors. The actual service decisions need not produce
   those tables everywhere.
3. At the identity first pulse the extension can be checked rigorously
   without noncommuting matrix operations. For each seam let the
   electric generator be $E_e Y$, the link $\exp(x_eY)$, with
   $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$. Initially $E=x=0$.
   For ring orientation signs $B_{ve}$, degree $m_v$ and
   $\phi_v=\sum_e B_{ve}x_e$, the [action](../../unison_loom/ACTION.md)
   gives exactly

$$
 E'_e=E_e+J_e-\sum_v B_{ve}\frac{12}{5m_v}
  [\sin(\phi_v/3)+\sin(\phi_v/2)],\qquad
 x'_e=x_e+E'_e/3.
$$

The triplet imaginary trace of the generator is $E_e$. Evaluating
the extension at zero with 640-bit Arb balls excludes zero for every
tested contrast at $H$. This is a **nonidentity proof**, never a
substitution of a quiet initialization for the measured sphere.
The identity setting actually fails [several priority constraints](FEASIBLE.md).

4. The [zero set of a nontrivial real analytic function](https://arxiv.org/abs/1512.07276)
   has Lebesgue measure zero. The original first angles have a joint
   density. Intersecting their null set with selection of the measured
   integer tables preserves probability zero. Conditioning on that
   selection is valid by the [priority certificates](feasible.json).
   The finite union over all seams is still null. This argument
   requires no independence after selection.

To find one of the positive-probability witnesses we varied first angles
on seams of one port. An infeasible priority system gives a nonnegative
combination of its inequalities cancelling all closing-error variables.
We used those inequalities and gradients of the commuting update to
select [angles for B15](b15_phases.json). The [independent check](feasible.py)
verifies the final strict inequalities directly. The optimization and
the identity evaluation are calculations in the proof. Neither generates
a new observational record.

## What a machine or detector sees

| Pair | Last $H$ | Certified nonzero at $H$ | Already unequal there in the actual floating-point records | Smallest absolute witness at the identity |
|---|---:|---:|---:|---:|
| B15 | 37 | 1,920 | 1,790 | $3.03\,10^{-23}$ |
| B109 | 131 | 1,920 | 1,743 | $4.13\,10^{-26}$ |
| A reply | 198 | 1,920 | 1,731 | $1.42\,10^{-25}$ |

The [receiving seam tests](test_analytic.py) recover **367 shortest
paths** of length 14 between seams 4 and 1882 in either direction.
The B109 comparison also changes seam 730 at launch. It ties for
earliest possible effect at 4. In the other direction only 4 is
an earliest source for 1882. At B15 there are five tied sources for
4 when later transfers are counted.

| Launch | Receiving seam | $H$ | First absolute closing difference above $10^{-5}$ |
|---|---:|---:|---:|
| B at 16 | 4 | 30 | 39 |
| B at 110 | 4 | 124 | 141 |
| A at 174 | 1882 | 188 | 203 |

For B109 and the reply the first numerical differences on these
seams are of order $10^{-15}$ and $10^{-14}$. The closing instrument
has standard deviation $\sqrt3$. A floating-point equality or
inequality at such scales cannot establish the exact contrast.
The table separates the conditional implication from what this
specific simulated detector resolved. The theorem has no positive
lower bound on the size in a random history.

If A 124 and B 188 are interpreted as first light arrivals, B spans
78 increments and A spans 50 between reception and reply. Subtracting
at equal rates and dividing by two gives 14. Interpreting this as
range additionally requires reciprocal static flight and known
latencies. The setting at A was prearranged. Neither observer timed a
resolved echo at those labels. The [timing obstruction](CORNER.md)
tests precisely the stronger interpretation.
