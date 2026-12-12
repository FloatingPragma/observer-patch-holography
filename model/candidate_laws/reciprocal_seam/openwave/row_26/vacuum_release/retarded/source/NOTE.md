# What a kick tells the source owners

Four neighbours can weigh the recoil of the lower tag before anyone looks at a distant receiver. On one family, raising the source work slows the tag's response to an impulse and increases the receiver's inward acceleration contrast. A second family gives **the same recoil and total work with zero acceleration contrast**. Which contact carries the change matters.

[Ideal probabilities](readings.json) · [Calculation](source.py) · [Independent checks](test_source.py) · [Scalar proof](Source.lean) · [Receiver calibration](../RECOIL.md)

## The source comparison

The four owners $C,B,A,D$ sit in path order on the regular chart of the [release experiment](../ASYMPTOTIC.md#the-measured-comparison). Owner $B$ collects the four owners' and their neighbours' reports on separate copies. The middle contact is $BA$. Average its two mirror placements and all six edge directions with equal weights. In the second placement label the outer neighbours so that $C$ touches $B$ and $D$ touches $A$. Only the middle contact drives the field during the remote experiment.

Use one lower and the three colours in an equal symmetric sum over colour orders. The surrounding owners have upper singles. Each location of the lower has its own minimum electric field and the c5 vacuum. The amplitudes for the four locations in path order are $(1,1,s,s)/2$ with $s=\pm1$ of mean $h$. Keep all outcomes, including those on which the tag lands outside these four positions. No one measures its initial position on a coherent copy.

These are calculated probabilities on the regular chart with the same one-hop visibility $F=0.9605141775877813$ as the second band in [the mesh replay](../release/readings.json). The replay records the hash of that input. This uses no archived tag releases. The one-hop electric write has magnitude four in thirds of the electric unit. All exposures use the isolated unit-gap hand.

## Two independent readers at opening

**Work.** Measure each contact's odd probability on fresh copies. On an internal contact the two colours exchange quietly if the lower is elsewhere. When the lower is on that contact, the real overlap of the two orders is the sign mean $r$ times $F$. The unconditional odd probability is $(1-r F)/4$. Here $r=1,h,1$ in path order. The six outside contacts each exchange an upper with a different stock. Each gives odd probability $1/2$. Other upper pairs are quiet. The full opening material work and its change are

$$
 W_h=\frac{15-F(2+h)}4,\qquad
 \Delta E_A=W_h-W_0=-hF/4 .
$$

Every load is one. The load term vanishes. A field-energy observable diagonal in the material words has the same mean in these preparations since every word has the same probability and dressing across the comparison. This includes the minimum-field and transverse contributions at opening, also with the same probe present. Their absolute values need not vanish. The quoted difference does not weigh an external controller, the cost of preparing signs, or work during the drive.

**Recoil.** Give the lower a phase $e^{ikY}$ on matched copies before any field wait. In face pitches set $\ell=\sqrt3/6$, $k\ell=\pm\pi/3$. Pick a parallel matching uniformly from the three directions and apply a half exchange. The field step is parked. Report high or low endpoint and jump length $j\ell$, with $j=1,2$. With pre-kick real amplitudes $a,b$ at the low and high endpoints the high probability conditional on choosing that direction is

$$
 (a^2+b^2)/2+abF\sin(jk\ell).
$$

The low probability reverses the cross term. An outside jump has one amplitude zero. Disjoint operations elsewhere on the matching cancel on tracing their outputs. Let $S_j^\pm$ be high minus low for class $j$ among all trials at that sign. As in the [terminal kick reader](../../recoil_mass/README.md), set

$$
 A_j=\frac{3(S_j^+-S_j^-)}{4\sin(\pi/3)},\quad
 B=\ell^2(A_1+4A_2),\qquad m_{\rm tag}=1/B.
$$

The two sines agree at this kick. Each $A_j$ recovers the sum of products $abF$ at that jump. The derivative of the all-contact initial velocity $\ell\sum_j j A_j\sin(jk\ell)$ at zero kick gives $B$. The calculation of $B$ consumes only the two four-bin distributions and the kick and ruler calibrations. The independent check compares its velocity prediction with the direct commutator at $k=0.63$.

## Which preparations have positive recoil?

Write $u$ for the **unit** direction of the middle edge and $d$ for that of the two parallel outside edges. The actual step length is $1/\sqrt3$. Differentiating the velocity for one ordered chain gives the tensor

$$
 M=\frac F{12}(2dd^\top+h uu^\top).
$$

At negative $h$ a single placement has a negative eigenvalue. At zero it has a zero eigenvalue. At fixed $u$, the two $d$ axes lie at $\pm60^\circ$ to $u$ up to sign. Averaging the velocities over the two placements gives eigenvalues $F(1/2+h)/12$ along $u$ and $F/8$ perpendicular to it. Both are positive in the three primary banks. Averaging over all six orientations gives $B=F(2+h)/24$. Take the reciprocal **after** averaging the velocities. The inertia is that of the prepared lower tag under a common impulse on the ensemble. A uniform translation of all four stocks is a different experiment.

| Mean sign $h$ | Full opening work | Tag inertia | Work change | Inward change per rate at $R=32$, $T=334$ |
|---|---:|---:|---:|---:|
| 0 | 3.269743 | 12.493309 | 0 | 0 |
| −1/8 | 3.299759 | 13.326196 | 0.0300161 | $1.02528\,10^{-9}$ |
| −1/4 | 3.329775 | 14.278067 | 0.0600321 | $2.05056\,10^{-9}$ |

The fixed-edge parallel derivative vanishes at the control $h=-1/2$ and is negative at $h=-1$. Both have a positive six-direction average. [Lean](Source.lean) checks the mirror contraction, the positivity domain, the half trace, $\Delta E_A=6(B_0-B_h)$ and the matched control given these scalar inputs.

## Which work reaches the receiver?

During the source drive the lower can move only between $B$ and $A$. When it is at $C$ or $D$, the middle colours are symmetric and exchange quietly. These three sectors remain orthogonal in every receiver-only observation. The only changing term visible to the receiver is the $BA$ coherence. Twice its real part times the one-hop overlap is $hF/2$. Relative to the opposite-sign pair contrast of the [retarded calculation](../ASYMPTOTIC.md), the multiplier is $-h/4$. Dividing by the measured change $-hF/4$ therefore preserves the predicted response per unit work. The last column applies this finite identity to the mesh's initial acceleration derivative. It is a prediction using the mesh readout at a common release setting. The [rest-adjusted receiver](../RECOIL.md) has a separate calibration.

For the matched control draw independent signs on the three successive edges with means $(7/8,0,7/8)$. Set the first amplitude positive and propagate these relative signs. At the same sharp populations the odd probabilities have the same **sum** as for $h=-1/4$. After orientation averaging, all four kick bins at each sign agree as well. The middle-contact coherence is zero, exactly as at $h=0$. The remote contrast against that reference vanishes for the entire middle-contact schedule. The source owners distinguish the two banks by reading the middle parity separately. Neither total opening work nor averaged tag inertia alone predicts attraction on this class. A rest energy, whole-body recoil and ordinary gravitational strength require further identifications.

## Replay

From the repository root with the research Python environment run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/source
python -B "$d/source.py" --verify
python -B -m pytest -p no:cacheprovider -q -W error "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Source.lean")
~~~

The probability calculation uses Python's standard library. The tests enumerate native electric swaps and all colour words. The stored values are ideal means subject to numerical roundoff and the input mesh calibration. They have no finite-count or laboratory uncertainty estimate.
