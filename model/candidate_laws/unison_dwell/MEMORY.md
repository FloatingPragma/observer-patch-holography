# Finite quantum memory for a capped Counter experiment

**1 and 2a · L1 and L2, no launch.** Stop at settlement or after 256
active writes. If still active at the cap, report timeout in both models.
For every allowed allocation-sign path, **960 qubits per corner** suffice
for a finite oscillator implementation whose full binned journal
differs from that of the ideal adaptive instrument by less than
\(2^{-40}\) in trace norm, hence \(2^{-41}\) in total variation. Include
all gate flags, with zero flags in the ideal model. This bounds any
event the receiving homes compare on these records, including any
counter path or any reset. The bound averages over the rate reports
that determine the counters. It gives no uniform conditional estimate
on a selected rate history.

This is a conservative existence bound. No matrices of the stated
dimension were executed. The [Arc budget](../unison/round_screen/MEMORY.md)
uses fixed propagation and Gaussian tails. Here the propagator can
switch with the reports, so we bound the second moment of every ideal
prefix before inserting cutoffs.

## A common alphabet and clock

Use the [active sequence](../unison/candidate.py) and [Counter
rule](counter.py), \(s=h=1/3\). Per opening edge store the mean
\(Y=(\mathrm{lo}+\mathrm{hi})/2\) and standardized contrast
\(Z=\sqrt{s}(\mathrm{lo}-\mathrm{hi})/2\) separately. Also store the
closing edge report and, per corner, both pin reports and the rate.
The launch column is identically zero.

* For each scalar partition \([-2^{20},2^{20})\) into left-closed
  intervals of width \(2^{-12}\), plus a lower and an upper tail.
  Zero is a boundary of the contrast bins. Resolve the measure-zero
  case \(Z=0\) by the nonnegative side in both mathematical instruments.
* Split the two rate intervals containing \(-\sqrt6\) and \(+\sqrt6\)
  at these thresholds. Assign equality to the busy side at each.
  The largest alphabet has \(2^{33}+4\) symbols, fitting 34 bits.
  Interior bin centres are optional display values. Test decisions by
  bin membership. Keep both tails as ordinary outcomes.
* The contrast sign decides the odd writes. The rate bin decides
  \(b_i={\bf1}_{|r_i|\ge\sqrt6}\). The hand sees the mean of the three
  **current** shares before the counters change. It uses the existing
  phase, basis, transfer trigger and reset. Only after this write does
  the [counter update](COUNTER_BOUND.md) take effect. The same binned
  prefixes therefore choose the same next gates and hand probabilities.
  The cap counts writes on the active journal. Elapsed proper time is
  not assumed.

The two opening errors are independent Gaussians of variance \(2/s\).
Their contrast is a fresh standard normal independent of their mean
error, the common signal and all recoils. It can be drawn separately,
including on the finite implementation. Thus one can fix the opening
loads, ballots and the entire path of allocation signs, including the
stop, without conditioning the field on its future rate decisions.
The same proof holds after mixing these paths. No estimate of the
timeout probability or of the probability of a pointer tail is needed
for this comparison.

## The instrument being approximated

Write \(G\) for the signed edge matrix, \(m=c_0/(2R)\),
\(c_0=\sqrt{3/2}\), \(D=\operatorname{diag}(d_i)\),
\(s_{ij}=(d_i+d_j)/2\), \(V_i=m^2d_i+(Ld)_i/4\), using the
[chart and operator definitions](COUNTER_BOUND.md). For a report \(y\)
on the linear observable \(F\), take
\[
 B_y(F,\sigma,\tau)=(\sigma/\pi)^{1/4}
       e^{-\sigma(F-y)^2/2}e^{-i\tau F^2/2}.
\]
As in the [Gaussian measurement calculation](../chime/FIELD.md),
the report imprecision has variance \(1/(2\sigma)\), the independent
conjugate recoil has variance \(\sigma/2\), and the phase gives the
linear shear. For example at spectral arguments \(v\pm z/2\) the
two real factors yield
\(\exp[-\sigma(v-y)^2-\sigma z^2/4]\) times the normalization.
Integrating all outcomes leaves a shear with Gaussian displacement
noise. The same calculation at each reached history gives the joint
ideal sampler, starting from independent thermal oscillators of mean
occupation one, quadrature variances \(3/2\) and \([x_i,p_j]=i\delta_{ij}\).

Apply the following groups in order, increasing index within each.

| Group | Observable \(F\) | Precision \(\sigma\) | Phase coefficient \(\tau\) |
|---|---|---:|---:|
| Opening edge mean | \((Gx)_{ij}\) | \(s/2\) | \(h s_{ij}/2\) |
| Opening pin | \(mx_i\) | \(s/2\) | \(hV_i/(2m^2)\) |
| Load displacement | unitary \(e^{iJ_{ij}(Gx)_{ij}}\) | — | — |
| Rate | \(p_i\) | \(s\) | \(hd_i\) |
| Closing edge | \((Gx)_{ij}\) | \(s/2\) | \(h s_{ij}/2\) |
| Closing pin | \(mx_i\) | \(s/2\) | \(hV_i/(2m^2)\) |

Here \(J_{ij}\) denotes the observed signed gain on the edge, with
\(|J_{ij}|\le1\). The position functions in the ideal opening commute,
so the load displacement can follow the pins. The table combines the
original and correcting phases before the finite projection. In
particular a negative pin phase is allowed. The read strength and the
recoil stay fixed. The momentum shears are \(-hKx/2\) with
\(K=G^T\operatorname{diag}(s_{ij})G+\operatorname{diag}(V)\).
The drift is \(hDp\). These are the [Action](action.py) strokes with
the [curvature term](curvature.py).

Keep \(k=2^{960}\) number levels on each corner. Prepare the normalized
truncation of probabilities \(2^{-j-1}\) for \(0\le j<k\).
For each bin integrate the **operation**
\(\int_{\rm bin}B_y\rho B_y^\dagger\,dy\). Use one outcome for a
displacement. Embed the finite input locally for this definition.
On the operated outputs use the projection \(P\) onto their kept
product block. Keep \(P\sigma P\) with flag zero. On the complementary
branch trace out the rejected local outputs and return their ground
product with flag one. Preserve the other corners and the bin in either
case. Continue with the same controller, ignoring flags for feedback.
These completely positive branches sum to a trace-preserving map.
The [finite gate construction](../chime_v2/CUTOFF.md#what-is-finite)
uses at most \(k^4\) Kraus operators per bin and flag on at most two
corners. This specifies a finite instrument by integrals. Gate synthesis
accuracy and workspace remain separate.

## Adaptive energy estimate

Take \(n\le162\) corners and \(E\le480\) edges. On any ideal prefix
write \(e\) for the root mean square norm of the vector \((4x,p)\),
including the average over the existing record branches. Initially
\(e=\sqrt{17(3/2)n}<65\). In this calculation the previous bins may
choose any permitted share pattern. For one write that pattern is fixed
before its first measurement and stays fixed through the last. Hence,
branch by branch, we may sum over current outcomes to bound the moment
at each partial layer. The nonselective noises above then apply.
All operator norm bounds below are uniform on the earlier branches.
The triangle inequality for root mean squares requires no independence
between those branches and the input energy.

**Partial layers.** The [all-level estimate](COUNTER_BOUND.md) gives
\(\Gamma<12.471\), \(m^2<0.545\), and \(\|G\|^2\le2\Gamma<25\).
Any subset of the edge and pin kick terms has symmetric coefficient
of norm at most
\(2\Gamma+m^2+\Gamma/(4M)<29\), by the same absolute bound on the
diagonal correction. In \((4x,p)\) the shear block has norm at most
\(h\,29/8<3/2\). The rate drift block has norm at most \(4h<3/2\).
A unit triangular shear with off-diagonal norm \(a\) has norm at
most \((\sqrt{4+a^2}+a)/2\). Thus a full or partial coherent shear
or drift costs at most a factor two.

The RMS sizes of the additive disturbances, also on each partial layer,
are bounded by
\[
 \begin{aligned}
 \text{kick recoil}&\le\sqrt{(s/4)n(2\Gamma+m^2)}<19,\\
 \text{load impulse}&\le\|G\|\sqrt E<110,\\
 \text{drift recoil}&\le4\sqrt{ns/2}<21 .
 \end{aligned}
\]
Use 130 for the combined opening contribution, 21 for drift and
19 for closing. The load estimate allows an arbitrary subset of the
recorded displacements.

**Whole coherent pass.** A sharper factor than multiplying the three
partial bounds follows without commuting \(K,D\). Put
\(A=D^{1/2}KD^{1/2}\). By the frozen bound \(0\prec h^2 A\prec4I\).
In the scaled variables the pass matrix is
\[
 \begin{pmatrix}
 I-h^2DK/2 &4hD\\
 -(h/4)(K-h^2KDK/4)&I-h^2KD/2
 \end{pmatrix}.
\]
Both diagonal blocks have norm at most \(\sqrt2\) by similarity
to \(I-h^2A/2\), since \(I/2\preceq D\preceq I\).
The lower left uses
\(K-h^2KDK/4=D^{-1/2}(A-h^2A^2/4)D^{-1/2}\) of norm at most
\(2/h^2\). The two off-diagonal norms are therefore at most \(4/3\)
and \(3/2\). Adding the norms of the block diagonal and block
off-diagonal parts gives a factor below three.

Consequently one pass sends \(e\) to at most
\(3e+2(2\cdot130+21)+19=3e+581\). In particular \(e+300\) grows by
a factor at most three. At pass boundaries
\(e+300<365\cdot3^{256}<2^{416}\), since \(3^{17}<2^{27}\).
At every intermediate gate the partial bounds give less than
\(8(e+300)<2^{419}\). Thus the mean total occupation is less than
\(2^{838}\) everywhere. This deliberately loose estimate allows
repeated switching. It uses no hypothesis of a common conserved energy.

## Total error and record size

On every **ideal** prefix the next joint output projection fails with
probability \(p\le2^{838}/k=2^{-122}\) by the occupation bound.
This is averaged over reported outcomes, with all prior bins retained.
Projecting a purification changes the unnormalized output by at most
\(2\sqrt p\) in trace norm. The flagged replacement contributes
another \(p\). Extend this operation to the full space and telescope
with ideal prefixes and trace-preserving finite suffixes, including
their adaptive controllers. Each insertion costs at most \(3\sqrt p\).
Each normalized initial truncation costs \(2\cdot2^{-k}\).
No success conditioning enters. With
\(C=256(3E+3n)\le493{,}056\) gates, including a displacement slot
even for a zero gain, the trace norm error is at most
\[
  2n\,2^{-k}+3C\,2^{-61}<2^{-40}.
\]
The same bound holds after ordinary copying, clock reads and delivery
of the common binned data. It concerns the law of **the same bins**.
It does not estimate a density on unrounded reports, an unbounded
energy statistic or the likelihood of individually identified rare
rate paths.

At the largest size there are also 493,056 scalar slots. One copy of
their 34-bit symbols, one flag per gate and one timeout bit need at most
**17,256,961 bits**. At L1 and L2 the counter capacities are 5 and 9,
so four classical bits per corner suffice for a current count. Opening
data, lengths, load reports, hand registers, routing, duplicate copies,
and compilation resources are separate. Flags remain visible even
on a timeout. A replay that rounds an existing ideal journal checks
the reader and its bins only.

## Check on the delivered reports

The [bin reader](bins.py) on the [eight Counter histories](bins.json)
counts 290 active writes across trials, 470,700 scalar symbols, no
tails, 117,240 contrast signs, 39,660 rate decisions and 9,491 actual
hand reads. All allocation signs, decisions and shares agree after
binning. On these histories the first-write outside-source score
changes from 2.245437 to 2.245436 nats when using the rate bin centres.
This checks one numerical statistic on the archive. The trace guarantee
compares two binned laws and does not bound that rounding change for
arbitrary data.

From the repository root, use the folder containing the eight
subdirectories of [Counter packets](COUNTER.md).

~~~sh
python -m model.candidate_laws.unison_dwell.bins model/candidate_laws/unison_dwell/records
python -m pytest -q model/candidate_laws/unison_dwell/test_bins.py
~~~
