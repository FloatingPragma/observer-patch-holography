# What can a pair of observers learn from a turn of the material stock?

## Design before the full comparison

This is a retrospective test for [OW-01](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#simplest-test-per-criterion).
The electric assignment and the target are known. An exploratory calculation on the
chart certificate found that vertex turns at ports 3, 8, 3 give the weak rotation
$-i\sigma_z$. Combining it with the negative quarter turn on an antipodal pair
should leave the upper weak input at home, exchange the lower input and exchange
the double. The earlier search used the weak basis to choose this word. It did
not measure the return probabilities. No hidden trials or claim of blind discovery.

Observers 17 and 14 on the complete Level 1 ring share a booked gateway.
Test one stock at 17 against a vacancy at 14. On fresh copies, apply a
coherent half exchange, turn the stock at 14, undo the half exchange and
compare both occupancy records. Hold propagation and any unused recorders
between these operations. The two paths must remain indistinguishable until
recombination. Count a blank pair separately. Two vacancies carry no
distinguishable order.

Use the two oriented frames, the chart ordering in the
[compiler](../../../coupled/make_tables.py) and the two signed words for each of the
60 [certified proper maps](../../../coupled/gauge/atomic-rechart.json).
Check all 12 ports and both pulse signs. Keep the compiler's 120 forward and
inverse entries distinct from the 120 lifts of the proper maps. Require exact
weak covariance and agreement with the compiled pulse convention. Find every
shortest vertex word for either signed lift of the desired half turn, counting
each complete vertex turn as one letter. Enumerate lengths zero through three.
Make no minimality claim among arbitrary pulse programs.

Use the phase of the determinant double under one signed exposure to define
the phase unit. Check one complete cycle of that reference. Vary the lift,
reverse the pulse sign, omit the chart, withhold all turns and retain a record
of the split order. Require the weak sign assignment to reverse under either
single sign change and the double reference to survive it. A path record must
destroy the order contrast. A counterexample to any of these predictions,
a disagreement on the frames or a residual dependence on a calibrated
electric shift invalidates the corresponding claim.

**Choice ledger.** The material frames, determinant double, vacancy and
signed pulse menu come from the [law](../../../SPEC.md#material-repair-and-booked-measurements).
The ring supplies an enrolled edge. The near and far stations, sequences,
negative sign, weak axis, definite inputs, coherent splitters, held links and
return-order detector are apparatus choices. The released terminal program
does not execute this comparison. Check how much the returned orders say about
integer weights, possible aliases and a competing electric response before
claiming a physical charge. The [maintainer's ruling](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690)
requires the whole unit and the exclusion of halves to be outcomes.

## What each observer records

**One turn sequence separates the two weak inputs.** For an upper input,
observer 17 recovers the stock and observer 14 sees a vacancy. For a lower
input or a double, 14 receives the stock and 17 sees the vacancy. Neither
observer has to read the electrical signal. In fact these particular returns
are also predicted if both weak inputs carry half the charge of the double.

The Level 1 preparation gives enrolment rank 34 at slots 2 and 0, native
mouths 2 and 1 at owners 17 and 14 respectively. Only their geometry and
enrolment enter the replay. The observers use fresh copies, each with a
definite input at 17 and a vacancy at 14. In the first half exchange the
stock can go either way. The sequence at 14 acts on the arriving stock and
leaves a vacancy untouched. The observers undo the half exchange and each
records whether its own site is occupied. They compare these answers at
completion on that copy. Exposure counts identify the operation, with no
conversion to elapsed time.

| Action at 14 and record kept | Upper home | Lower home | Double home |
| --- | ---: | ---: | ---: |
| Chosen lift and negative pulses | 1 | 0 | 0 |
| Opposite lift of the same port map | 0 | 1 | 0 |
| Chosen lift and positive pulses | 0 | 1 | 0 |
| Omit the lift | ½ | ½ | 0 |
| Keep an intermediate order record | ½ | ½ | ½ |
| Withhold all turns | 1 | 1 | 1 |

Each entry is the exact probability that 17 is occupied. The other
observer's probability is its complement. With two vacancies neither
station sees any load. Treating those two identical preparations as
different paths would introduce a fictitious reference.

A half exchange is $(I+iS)/\sqrt 2$, with $S$ the full exchange including
its reversible link translation. The inverse uses the opposite sign.
For input $j$, write $T_j$ for that translation on the outward hop. If
the exposure at 14 has material matrix $W$, the amplitude at home in
component $k$ is the operator

$$
\frac{\delta_{kj} I+W_{kj} T_k^\dagger T_j}{2}.
$$

Summing the squared norms over $k$ gives $(1+\operatorname{Re} W_{jj})/2$.
The two diagonal histories leave precisely the same field because
$T_j^\dagger T_j=I$. A different final label cannot interfere with the
idle branch. Thus the identity holds for any unitary translations and any
normalized initial field. A distinguishable intermediate record removes
the cross term. This also explains why changing the electric shifts alone
cannot be falsified with these settings. The [return balance experiment](../../experiments/return_balance/DESIGN.md)
uses closed routes with different windings to make the shifts observable.

The [terminal comparison](../../../coupled/ELECTRIC_READERS.md#exact-chart-and-flux-calculation)
normally reserves a stock, executes a chart and a trial, and returns it
by full exchange. The coherent half exchanges, repeated turns before the
return, choice of lift and permission to act on a double are commissioned
uses of the material matrices. The determination assumes that intermediate
turns leave no other path record and that the link has no intervening
evolution. A detector that copies each transit would give the fifth row.

## How the word and the reference are checked

A signed common turn has weak block $\exp(-itQ_p)$ with $Q_p$ a
rank-one projector, and the double receives its determinant $e^{-it}$.
For $n$ repeats of $t=\pm\pi/6$ the double therefore has home probability
$(1+\cos(n\pi/6))/2$. It first exchanges with certainty at six and
first returns with certainty at twelve. This calibrates a primitive
character of the twelve-step menu. On these samples the cosine admits
both exponents $1$ and $-1$ modulo 12. It cannot distinguish their integer
aliases or establish an unwrapped continuous phase. The determinant
convention is given in the specification.

Write $\tau=(\sqrt5-1)/2$ and $\varphi=1+\tau$. Represent a weak
rotation by $(a,x,y,z)$ for $aI-i(x\sigma_x+y\sigma_y+z\sigma_z)$.
The [oriented frames](../../../../../experiments/joined_seam/current_epoch.py)
give the vertex turns $C_3=(\tau,0,-\varphi,1)/2$ and
$C_8=(\tau,0,\varphi,1)/2$. In the compiler a vertex turn is the
positive fifth turn at a port followed by the negative fifth turn at
its antipode. Quaternion multiplication gives

$$
 C_3 C_8=(1,-\varphi,0,\tau)/2,\qquad
 C_3 C_8 C_3=(0,0,0,1)=-i\sigma_z .
$$

Of 1, 12 and 144 ordered words at lengths zero, one and two, none gives
either signed lift of this half turn. At length three, 8 of the 1,728
words give the chosen sign and 8 give the other sign. The census allows
every vertex turn including the antipodal inverse. It concerns the weak
action of vertex turns alone. A programmed chart can contain many such
turns.

On each antipodal pair $Q_p+Q_{\bar p}=I$ and $Q_p Q_{\bar p}=0$.
Three negative $\pi/6$ pulses at each member give $iI$ on the weak block.
The combined action is $\sigma_z$, with determinant $-1$ on the double
and action $+1$ on the vacancy. The example uses ports 0 and 3 for this
pair. Any of the twelve first ports works.

The [receipt](chart.json) stores twice the quaternion coordinates as
integer pairs $[a,b]$ for $a+b\tau$. For each chart its stored last
coordinate is $2z$. With pulse sign $s=\pm1$, the upper and lower home
probabilities are $(1-sz)/2$ and $(1+sz)/2$. There are two different
120-entry lists. The two certificate words per proper map give 120
distinct weak rotations. The compiler chooses the shortest listed word,
breaking ties lexicographically, and uses it and its inverse. Its 120
slots give 87 distinct weak rotations. In both lists, zero-based index
113 gives $-i\sigma_z$ and 112 gives $+i\sigma_z$. Either sign of the
lift implements the same permutation of ports. Reversing it swaps the
roles of the weak inputs and keeps the double calibration. Even this
perfect contrast therefore needs a signed reference.

## What a primitive loop would add

For the [continuous group of material turns](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L365),
projection of $S(U(3)\times U(2))$ onto the weak block has kernel
$SU(3)$. A circle action on this quotient $U(2)$ is diagonal in some
basis with integer exponents $u,l$. Its determinant winds $d=u+l$
times. **If the physical circle has determinant winding $-1$**, neither
integer exponent can equal half that winding. The least squared length
$u^2+l^2=1+2u(u+1)$ occurs precisely at $\{u,l\}=\{0,-1\}$.
For general determinant winding the conclusion changes.

* A primitive circle embedding only needs relatively prime exponents.
  The scalar weak loop $(-1,-1)$ has this property and splits its
  determinant $-2$ equally. In the full colour-blind group the triples
  $(c,u,l)=(1,0,-3),(1,-1,-2),(2,-3,-3)$ are all primitive integer
  choices satisfying $3c+u+l=0$. Here $c$ repeats on all three colours.
  They give different shares of the double.
* The selected parity alone cannot distinguish quotient weights
  $(0,-1)$ from $(2,-3)$. Both have determinant winding $-1$ and the
  same signs at a half turn. A least-length condition would require an
  independent reason to minimize that quantity.
* The [finite menu](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L403)
  has closure with discrete colour determinants and identity component
  $SU(3)\times SU(2)$. It has no continuous determinant winding.
  [Character descent](../../../../../../Lean/Screen/GlobalFormCharacterDescent.lean)
  checks a congruence for given weights. It does not identify the
  physical electric circle.

This gives a material phase reference that uses no electric table.
To transfer its parity to electric charge, one would need a single
sign character of the additive electric transfers that agrees with
this comparator, including on the double and every proposed half.
Then doubling any transfer has sign $+1$ and cannot give the measured
double sign $-1$. Identifying such a character requires additional
evidence. For example, assigning equal electrical transfers to the two
weak letters keeps every material result above while their signs differ.
The present experiment by itself cannot select that identification.

## Replay

The release is 20261203-electric-seams-v1. The [run manifest](../../../runs/manifest.json)
SHA-256 is <code>dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a</code>.
The [program](chart.py) verifies this digest, the Level 1 file and the
chart certificate. It uses the signed words and the two reciprocal
enrolment slots. It never opens the electric array. The [tests](test_chart.py)
rebuild the rotations from the original symbolic frames and expand
sharp exchange histories independently. The word census and rotation
identities use exact integer arithmetic in $\mathbb Z[\tau]$.
Matrix cross-checks use absolute tolerance $2\times10^{-12}$ and no
sampling. Run from the repository root.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_01.port_reference
.venv/bin/python -B -m "$p.chart"
.venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_01/port_reference/test_chart.py
~~~
