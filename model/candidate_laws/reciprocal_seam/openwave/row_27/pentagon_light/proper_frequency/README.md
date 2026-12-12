# Two passive clocks between the same received marks

**Both clocks run faster farther from face 0. They disagree on how much faster.** For the same two pulses, the six-direction mean at face 9 exceeds that at face 4 by 422 parts per million on one clock and 564 on the other. Turning either apparatus can reverse the shift. One electric reading on each of two stationary preparations predicts each clock's rate.

The clocks need no repeated stock drive between events. A real frequency shift survives timing by received signals. These readings rule out a common change of proper rate as their sole cause. They do not establish gravitational redshift.

[Counts](readings.json) · [Acquisition](measure.py) · [Independent checks](test_proper.py) · [Finite algebra](Frequency.lean) · [Earlier driven clock](../return_clock/README.md)

## Who counts which events?

Use the [same Level 4 sphere](../README.md) with full enrollment, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The archive supplies wiring. These are new simulated experiments.

At face 429, owners 773 and 781 start clock A and send a unit electric circulation. At the first resolved full phase turn they send the opposite mark. That crossing is at local comparison 685, with accumulated phase magnitude 6.288125 radians. The turn is measured on repeated preparations. Emission is a commissioned replay using that calibration.

The three receiving stations use the [Collider field update](../detector.py) and fresh copies omitting each mark to isolate the two signals. Each compares its own clock phase at the two signed magnetic arrivals, keeping the earlier radiation in the second measurement. Its six electric sides record where the signal came from. The comparison with the separately marked central pilot gives the angular separation, with the same side weights at both arrivals within two divisions. The markers use the [earlier mean-signal resolution](../README.md#relation-to-the-released-packet-and-resolution). Comparing matching marks needs no common clock origin.

| Face | First clock edge | Arrival records in the replay | Opening from pilot | Mean A radians | Mean B radians |
|---|---|---|---:|---:|---:|
| 4 | 2–14 | 5, 690 | 40.8934° | 6.339729 | 1.952161 |
| 14 | 9–11 | 6, 691 | 28.0549° | 6.342003 | 1.953088 |
| 9 | 10–57 | 6, 691 | 30° | 6.342406 | 1.953262 |

Face 14 neighbours both others. The 429 to 9 route reverses the [30° comparison](../README.md#one-pulse-several-incoming-directions). The bearing is a measured opening on this screen. The regular continuation also gives 30°.

## One neutral assembly, two comparisons

Use six singles on the face rim in cyclic order, with upper neutral singles elsewhere. Clock A starts with charges $(-3,0,1,1,1,0)$ in thirds of $e$. Clock B starts with $(-3,0,1,1,0,1)$. The three positive stocks are distinct colours. Each clock compares this placement L with R obtained by exchanging the first two stocks. Rotate the whole arrangement through each of six orientations in turn, starting with the edge whose outward face normal points along the developed $+x$ axis. All comparisons are on separate copies.

Prepare the [minimum electric dressing and c5 vacuum](../../../row_26/vacuum_release/README.md) for L. Apply a coherent split on the selected edge, including its signed electric write $s=+3$ from the first to the second end. Park all matter. Run the field, undo the split and read two material quadratures. Repeat starting in R with the reverse write. Read both polarities of the optical program. This is Ramsey spectroscopy of the parked arms. The split, near-vacuum preparation, optical copies and phase analyzers are supplied.

**Predict the gap locally.** Let $E_L,E_R$ be the minimum electric fields with the two charge assignments. Their difference from an actual exchange, $E_L+s-E_R$ with $s$ supported on this edge, is divergence-free, hence orthogonal to each minimum. The [c4 phase](../../../row_26/vacuum_release/band_drift/LIMIT.md#one-field-step-between-exchanges) has a positive magnitude here of

$$
r=\frac{\|E_L\|^2-\|E_R\|^2}{108}
 =-\frac{s(E_L(e)+E_R(e))}{108}.
$$

For example at 2–14 the two signed seam readings are −1.167266754 and +0.835102272. They predict 0.009226791 radians per local comparison. Rounding both to billionths gives an error at most $3/(108\cdot10^9)$ in rate. The receipt retains these two readings for every placement. The field calculator instead uses both whole energies.

**Eliminate the pulse and transient.** Write $d$ for the real modal displacement of the split and $a_n$ for the common coherent field from the positive optical program at local comparison $n$. The signed fringe compares the held arm against the exchanged and restored one. For starting arm $h=+1,-1$ and optical polarity $b=+1,-1$ it is

$$
Z_{hb}(n)=\exp\!\left[\sum_j d_j^2(\cos n\theta_j-1)
+i\left(\sum_j d_j^2\sin n\theta_j-hnr-2hb\,d\cdot\Im a_n\right)\right].
$$

The [oscillator convention](../return_clock/path.py) advances by $e^{-i\theta_j}$ and a real kick $v$ on a displacement $x$ adds phase $-v\cdot\Im x$. Undoing the split leaves the displacement difference $hd_j(e^{-in\theta_j}-1)$. Conjugating that displacement by the common optical drive gives the last phase term. The independent test propagates both arms and every kick chronologically and checks all four complex fringes. No final field outcome is selected.

Unwrap the argument of $Z_{++}Z_{+-}\overline{Z_{-+}Z_{--}}$ and divide by four. This gives $-nr$ exactly, as the common transient and both signed pulse contributions cancel. The local gap bounds give $4r<\pi$ with ample margin. Take the phase *difference* between the two detected marks. The source trigger uses this same cancellation with only the first mark present. Each clock is inferred from ensemble records. No coherent feedback triggered by observing an individual copy is assumed.

## Can the signals define one proper rate?

If two clocks differ only by fixed calibration, both give the same ratio between stations for the same events, even with arbitrary individual phase origins. This necessary test uses neither the emitter interval nor any conversion to seconds. It also applies after averaging all six orientations with equal weight.

| Outer / inner | A excess, ppm | B excess, ppm |
|---|---:|---:|
| 14 / 4 | 358.00–359.38 | 472.79–477.27 |
| 9 / 14 | 62.83–64.21 | 86.92–91.38 |
| 9 / 4 | 421.54–422.93 | 561.98–566.46 |

For example, A in its first orientation gives 6.320352 at 4 and 6.344927 at 9. In its third orientation the readings are 6.432260 and 6.370161. The passive clock responds to the electric cost of changing an internal arrangement. A common lapse could coexist with device-dependent effects. These clocks alone do not identify such a lapse.

## What survives on refined screens?

Take the [mesh limit](../../../row_26/vacuum_release/mesh_limit/LIMIT.md) of large range $R$ in pitches, $R/K\to0$, on the same fully enrolled spheres. Keep each neutral arrangement fixed in pitch units. Choose an edge flow $J$ within the rim with the required divergence, possible by neutrality. For seam-by-face incidence $C$, every divergence-free flow on a sphere lies in the columns of $C$ by the cycle rank and Euler's formula. Orthogonal projection therefore gives

$$
 \|E\|^2=\|J\|^2-u^T(C^TC)^+u,\qquad u=C^TJ.
$$

Here $u$ has zero sum and bounded local support. The last quadratic uses the same two endpoint differences as the mesh proof, now integrating the heat kernel against $dt$ for the inverse first power. Area normalization cancels in this zero-sum form. After $j=0,1$ simultaneous translations by one lattice step (forward differences), the short-time bound is $C_m(1+t)^{-2-j/2}(\sqrt{1+t}/R)^m$ and the long-time bound is $Ct^{-2}R^{-j}$. For $m>2+j$ this gives $O(R^{-2-j})$ for the sphere-minus-plane term. The scaled tails outside $[\delta R^2,T R^2]$ are bounded by $O(\delta^{(m-2-j)/2}+1/T)+o(1)$. The earlier local kernel convergence thus identifies the leading term with the mixed derivative of the cone-minus-plane Green kernel on the diagonal contracted with the first moment of $u$ twice.

That mixed derivative has zero trace. Indeed the regular difference $H$ is harmonic separately off the tip near equal nonzero arguments, since the two point singularities cancel. The [angular heat representation](../../../row_26/vacuum_release/cone/README.md#the-smooth-correction) integrated with weight one gives, up to a constant, a weighted logarithm of the same image distance. On the diagonal this is a constant plus a multiple of $\log R$, harmonic in two dimensions. The diagonal Laplacian is consequently twice the mixed trace and vanishes. Rotation through six directions eliminates the leading quadratic. The mean rate correction is $o(R^{-2})$ and its first difference $o(R^{-3})$.

Both flat gaps are nonzero. Write $R_j$ for the effective resistance between rim vertices $j$ edges apart on the infinite regular honeycomb. The identity $\|E\|^2=-\sum_{i<k} q_i q_k R_{ik}$ for neutral charges gives the two gaps $(R_2-R_1)/36$ and $(R_3-R_2)/36$. Resistance to a fixed origin is harmonic away from it by translation and reflection symmetry of the Green diagonal. Its growth is logarithmic from the quadratic acoustic zero of the planar Laplacian. All second neighbours have the same resistance, so $3R_1=2R_2$ and the exterior minimum principle gives $R_3>R_2$. Thus even the fractional shifts lack a leading $1/R$ in this fixed local construction. A common static weak lapse underlying a nonzero inverse-square acceleration would have that term. This limit supplies no finite-size error bound at Level 4.

## Resolution and verification

Each signed quadrature uses $2^{46}$ simulated independent trials with seed 122702. We round probabilities to ten decimal places. A union bound over at most $2^{20}$ binary means and Hoeffding give simultaneous 99% coverage. The complex error radius is $2\sqrt{\log(2^{21}/0.01)/2^{46}}+2\cdot10^{-10}$. Each angular error is bounded by the arcsine of that radius divided by the measured contrast. The four phase errors are averaged, and both endpoint errors enter the interval. The bounds exclude floating-point, calibration, preparation and laboratory sampling errors outside this model. The receipt stores endpoint counts and hashes all banks in acquisition order as little-endian signed 64-bit integers.

[Lean](Frequency.lean) checks the scalar seam identity, phase cancellation, common-interval determinant and angular cancellation. The propagation, graph argument and limit are separate. Run from RER with the mounted release and adjacent Collider checkout.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
P=model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/proper_frequency
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.proper_frequency.measure --verify
python -B -m pytest -p no:cacheprovider -q "$P"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$P/Frequency.lean")
~~~
