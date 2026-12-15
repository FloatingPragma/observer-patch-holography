# Can the entropy rise with both angular means unchanged?

**Yes, after one supplied comparison that respects the doublet rotations.** This preparation leaves the full three-colour singlet family of the [angular maximum](angular_caps.md). The added comparison isolates exactly which extra variation the two means miss.

[Probabilities and entropies](spin_control.json) · [Direct readout](spin_control.py) · [Exact bounds and terminal checks](test_spin_control.py)

## First check the unfiltered trials

Use the [same source, marks and manifest](angular_caps.md#what-each-side-writes). Compute the 27-dimensional triple description from the 42-dimensional preparation, summing only terms with identical exterior reports. For each doublet count and spin d take the highest magnetic subspace, diagonalize its block multiplied by d, and include every eigenvalue once in the logical entropy. This is an independent calculation of the outcome of full class-register tomography on fresh trials. It uses no area or volume coefficients. It assumes that register can be measured. The angular apparatus acts on the unresolved spin factor and commutes with the class algebra. Separate copies avoid assuming that the joint implementation preserves both readings.

Both signed drives are positive preparations commuting with the completed sweep. The tests check the blank and the full 27-dimensional entropy deficit against the angular prediction at both ends. The cost in full entropy is between .00000050 and .00000060 nats on each signed drive. This accounts for the unequal magnitudes on reversal.

## A third variation

On the reference let the triple make one collective yes or no comparison just after DG at GHI, or after BC at BFA. Supply an instrument with positive square-root operations and effects
\[
 E_\pm(d)=(1\pm t\nu_d/p_d)/2,\quad
 p=(4,10,9,4)/27,\quad \nu=(-5,27,-42,20),\quad t=1/32768 .
\]
The effects sum to identity. Neither the inventory nor the paired doublet spin changes. They commute with the remaining internal turns GH then GI or BF then BA. The other turns are disjoint. The comparison can therefore be deferred to the final mark. Both arms occur with probability 1/2 and both are retained. The comparison is supplied, with no claim of spontaneous formation.

The blank remains uniform when the answer is forgotten locally. Conditional on the answer the spin weights are \(p_\pm=p\pm t\nu\), uniform inside each block. The rows \(1,a_d,w_d\) have rank three and annihilate ν. Thus both angular means stay exactly fixed, while
\[
 \Delta S_\pm=\mp t(67\ln2-42\ln3)-D(p_\pm\Vert p).
\]
The minus arm gains **.00000441324 nats**. The plus arm loses **.00001384668 nats**. For an exact sign bound let \(h=\max |t\nu_d/p_d|\). Taylor's formula bounds the relative entropy above by \(t^2\sum\nu_d^2/p_d\,/[2(1-h)]<.0000048\). Rational log enclosures give a gain greater than .0000043 for the minus arm.

Observers can distinguish these arms without spin labels. With aligned panels, **the probability of opposite directions differs by exactly 1/65536**. With uniform rotations the second moment of s changes by \(\mp t/30\). A third reading recovers the lost information. Adding it to an area definition would require independent geometric justification.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.spin_control` from the repository root.
