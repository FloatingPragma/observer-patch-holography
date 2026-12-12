# Do the pairs follow the direction of a single port?

**All 119 pairs tested along Z reported opposite signs.** Setting the
electric direction by a single primitive port would give at most an
86.2% chance per pair in the calibrated frame. Rotating the entire frame
once for all the recorded formation mouths also fails the comparison.
An electric response along Z with **any two different charges** gives
the observed perfect Z comparison. A separate electric measurement
resolves the amounts.

[Choices before the comparison](DESIGN.md) · [Peer records](archive.json)
· [Archive reader](archive.py) · [Results](result.json) · [Calculation](compare.py)
· [Checks](test_compare.py) · [Finite implication](PortResponse.lean)
· [Mixtures](MIXTURE.md) · [Alternative phase assignments](LIFTS.md)

## The records

Start with [the same conversion in three catalogues](../order_stabilizer/catalogue/README.md).
Footprint 30004708216267 at radius 3,000 has no booked return reading.
Keep that absence. Use the existing [signed detector survey](../../../coupled/ELECTRIC_READERS.md)
on that aperture, with its own observers. The release is
`20261203-electric-seams-v1`, Level 202, run manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.

After a double and a vacancy form a pair, one owner sends a product
to the booked receiver. The other holds its partner. Use idle trials.
On the corrected copy the receiver undoes the chart change before
return. The two owners compare binary signs along the assigned axes
without reading the link. These are ordered bookings on each observer's
record. No elapsed time enters. For example, 1430420902 and 1430420903
record 1 and 0 on corrected Z. Observer 1431203122 also records 1,
with a 0 at partner 1431203134 and the active copy at 1431203123.

From the 13,504,501 reporting owners the [reader](archive.py) checks
2,438,364 acquisitions and takes **all 989** idle original-pair records.
The partner and receiver copies reproduce every active row's joint
bits on both arms. Their nine settings reproduce all 27 deposited
counts. Different settings and arms use separate preparations.

| Equal axes | Opposite after correction | On the formation seam | On a different seam | Opposite without correction |
|---|---:|---:|---:|---:|
| X | 56/98 | 30/53 | 26/45 | 46/98 |
| Y | 59/124 | 38/72 | 21/52 | 73/124 |
| Z | 119/119 | 66/66 | 53/53 | 80/119 |

## Why the signs test a proposed cause

For a unit vector $m$, write $Q=(I+m·σ)/2$. Suppose two distinct
sharp shifts record the two eigenlines of $Q$ at formation. With
matching frames and an idle corrected return, the outward and inverse
translations cancel, even on the formation seam. The formation record
remains. Ignoring it removes the interference between the two orders of
the singlet. In each order the two products have opposite vectors
$m,-m$. Thus for active and held choices $i,j$,

$$
P(\text{opposite}|i,j)=(1+m_i m_j)/2.
$$

Equal shifts leave the singlet intact and give probability one on
**every** equal axis. That prediction fails on both X and Y. For
unequal shifts along Z the three probabilities are ½, ½ and 1. This
holds for shares 0 and 1, for ¼ and ¾, and for 180/361 and 181/361.
The [independent amplitude test](test_compare.py) traces the final
records for both routes. The amounts disappear as soon as the records
are orthogonal. This argument uses a sharp opening, no other order
record and no intervening free field advance.

Importantly, the [released terminal sampler](../../../coupled/coupled_run.cpp#L254-L267)
already implements the unequal-shift Z rule. It explicitly sets the X
and Y correlations on the active product to zero. The equal-shift
control recomputes the trace with coincident records. Editing a charge
file alone would leave that sampler unchanged. The count tests below
concern predictions for these simulated records under independent Born
draws conditional on the settings. They give no experimental significance
against nature and no independent derivation of the sampler.

## Testing the port identification

1. **One native direction per trial.** The [oriented weak frame](../../../../../experiments/joined_seam/current_epoch.py#L33-L48)
   has $m_z^2≤c=(5+√5)/10$ on every port. Proper recharting permutes
   those ports. Even allowing a different port on every trial, the
   probability of 119 opposite Z readings is at most
   $((1+c)/2)^{119}<2.06×10^{-8}$. The registered axis Z itself would
   give one. This test distinguishes the two hypotheses.
2. **The actual formation mouth with one unknown common rotation.**
   The six unoriented lines have counts 40, 35, 0, 0, 23 and 21.
   In the original frame put $M=\sum_j w_j m_j m_j^T$ using their
   observed frequencies. For any rotated detector axis $v$ the mean
   squared projection is $v^TMv$. The arithmetic mean bounds the geometric
   mean, so the perfect score has probability at most
   $[(1+λ_{max}(M))/2]^{119}$, about $1.38×10^{-13}$.
   A bound avoiding numerical eigenvalues uses the common squared
   overlap 1/5 between different lines. Then
   $\mathrm{tr}(M^2)=(1+4\sum w_j^2)/5$. Apply Cauchy–Schwarz to
   $M-I/3$ and $vv^T-I/3$ to bound the mean squared projection by
   $(1+\sqrt{6\mathrm{tr}(M^2)-2})/3$. This alone gives probability
   below $2.25×10^{-13}$. The bound allows a fixed common rotation of
   the indexed mouths. Mapping every mouth independently to Z, or
   always using one fixed port with a freely chosen rotation, evades it.
3. **What if the link only partly distinguishes the orders?** For a
   common population in the native frame let $e_i$ be the probability
   of matching signs at $i,i$. An order overlap $γ$ gives
   $e_i=(1-\operatorname{Re}γ)(1-m_i^2)/2$. The [finite inequality](PortResponse.lean)
   gives $e_Z≥α(e_X+e_Y)$ with $α=(1-c)/(1+c)$, also after mixing
   ports and overlaps independently of the axis setting. Write $K_i$
   for the observed matching counts. The nonnegative statistic

   $$
   \mathbf1_{K_Z=0}(1+119α/98)^{K_X}(1+119α/124)^{K_Y}
   $$

   has expectation at most $\exp[119(α(e_X+e_Y)-e_Z)]≤1$ by the
   binomial formula and $1+x≤e^x$. Its observed value at 42, 65, 0
   gives an upper tail bound of $5.18×10^{-8}$ by Markov's inequality.
   This requires independent draws from the same population across
   settings. Tests 2 and 3 are follow-ups on the same records.

## Where a whole unit really does emerge

A material observer can erase colour information while preserving every
weak comparison. For the full five-level matrix the trace-preserving
conditional expectation onto the algebra of scalar colour and arbitrary
weak blocks is

$$
E\begin{pmatrix}A&C\\ D&B\end{pmatrix}
=\operatorname{diag}((\operatorname{tr} A)I_3/3,B).
$$

It is unique because pairing its output with any retained observable
$F$ must give $\operatorname{tr}(F E(X))=\operatorname{tr}(F X)$.
This fixes all retained entries. For the [signed port pulses](../../../coupled/make_tables.py#L17-L35)
the measured difference $(U_p^+-U_p^-)/i$ equals $H_p=P_p⊕(-Q_p)$
at the registered angle. Its reduced spectrum is **⅓, ⅓, ⅓, 0, −1** for
every port. Its weak trace is −1. No electric numbers enter this calculation.

There is a finite way to implement the averaging on matched material
copies. These words are proposed apparatus. The archived idle pairs
did not run them.

* Take a positive pulse and the positive pulse at its antipode six times.
  Their product $D_n$ acts as $2nn^T-I$ on colour and $-I$ on weak.
  Indeed the two colour projectors sum to $I-nn^T$, and the two weak
  projectors sum to $I$. There are six choices of line.
* Let $T$ average conjugation by these six words. Average conjugation by
  the 30 ordered products $D_nD_k$ on distinct lines to get
  $U=(6T^2-I)/5$. Every product fixes the weak block pointwise and
  acts as identity on weak stocks, the double and vacancy.
* Apply $(19I+125U)/144$ followed by $(I+15U)/16$ to the comparisons.
  Each factor just mixes idle and the indicated ensemble. On colour,
  $T(A)=-A/3+4(\operatorname{tr}(A)I+A+A^T)/15$ by the second and
  fourth moments of the six lines. Their second moment is $I/3$,
  the fourth moments on repeated coordinates are $1/5$ and on two
  distinct squared coordinates $1/15$, and odd moments of total degree
  four vanish. These follow by substituting the three placements of
  $(0,1,φ)$ and the two relative signs, normalized, $φ=(1+√5)/2$.
  Thus $T$ has factors −⅓ and ⅕ on skew and traceless symmetric colour,
  and ⅓ on mixed blocks. The corresponding factors of $U$ are
  −1/15, −19/125 and −1/15. The two averages kill all three and
  preserve the desired algebra. The [replay](compare.py) also checks
  the action on all 25 matrix units.

Two controls matter. A reduced pulse matrix has colour amplitude of
squared modulus $(5+2√3)/9<1$. It cannot serve as a unitary electric
phase. And [positive averages of the original twelve generators](MIXTURE.md)
with scalar colour have a weak gap at most 0.419471 in parent units.
Conjugating a port before averaging is a different operation.

## The exact missing condition

In Pauli coordinates the divided commutator of traceless weak currents
is a cross product. Suppose a proposed correspondence preserves the
brackets of a right-handed frame with first axis the primitive weak
direction. Call the images $x,y,z$. If $x×y=z$, $z×x=y$ and $y≠0$,
then $|x|^2=1$. The vector triple product proves this without assuming
a scale for $x$. For a weak response $-(dI+x·σ)/2$, with signed double
response $-d$, [Lean](PortResponse.lean) proves that the gap squared
is one and a product is silent exactly when $d^2=1$.

This separates two questions. The material analyzer has the unit gap
and the calibrated parent. Its primitive direction fails the observer
test above. Allowing a new alignment still requires a physical reason
to identify its action and real parent exposure with the link.
[Determinant twists](LIFTS.md) preserve the continuous group image, all
booked pulse words, the colour third and the normalized parent while
allowing two nonzero, unequal weak shares. A [direct delivery](../quiet_currents/README.md)
separates those amounts using the actual electric writes.

**OW-01 stays Partial, expected 🚧.** The [outcome clause](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690)
retains the impossibility of a half split. The deployed assignment
supplies that outcome. Neither the material reduction nor the archived
basis measurement selects its magnitude independently.

## Reproduce

From the research root, use Python with NumPy and SymPy. The archive
command verifies the mounted run and the compiled source digest. The
other checks use committed inputs.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/port_quotient
.venv/bin/python -B "$p/archive.py"
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.port_quotient.compare
.venv/bin/python -B -m pytest --import-mode=importlib -q -p no:cacheprovider "$p"
(cd Lean && lake build Mathlib.LinearAlgebra.CrossProduct && lake env lean -DwarningAsError=true "../$p/PortResponse.lean")
~~~
