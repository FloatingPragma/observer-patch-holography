# Which part of a momentum transfer comes from the pair?

**The three measured transfers give the same electric slope, 1/36 radian per link per count.** A change in the exchange rate and uneven one-body prices move the largest transfer bin from .02495 to .01909 while leaving that slope intact. A price added only at separation seven passes every short calibration and fails all three longer tests.

[Observer calculation](cut_vertex.py) · [Port frequencies](cut_vertex.json) · [Independent replay and bounds](test_cut_vertex.py) · [Earlier one-count aperture](../threshold_readout/pair_vertex.md) · [Different charged flight with an applied step](impulse_scale.md)

## 2a · Compare two charges with no applied step

Use the [opposite-charge preparation](../threshold_readout/pair_vertex.md#what-the-observers-compare) on the Level 1 guide, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The observers in order are 14, 32, 35, 34, 73, 53, 55, 54, 57, 77, 79, 76. Keep the external balancing colours at 15 and 22, all transported electric writes and the same parked exterior. These are simulated follow-ups on the registered rule. The vacancy background makes both reports electrically distinguishable from their surroundings. No extra circulation or change of rule enters the main result.

Index a report by (x,y), the colour and lower addresses, always distinct. All holders count from the matched release, including waits. At count one the contacts start at 2,6,10. Each report can stay or move to its partner. Thus the 132 ordered pairs fall in blocks of at most four, including the waiting reference r=(0,1). On fresh attempts launch (r+z s)/√2, for z=1,−i and a chosen input s outside the reference block. At count one compare r with a possible output t of s in the plus and minus ports. Keep failures. The two differences give the real and imaginary parts of

    U[t,s] = conjugate(U₀[r,r]) U₀[t,s],

where U₀ is the actual one-count propagation. This needs supplied coherent preparation and routing, a common phase convention for the electric writes and a detector calibrated on the same routes. A surviving address mark spoils the measurement. The real symmetric generator makes U symmetric, so one triangle suffices. In the receipt take ordered pairs lexicographically, blocks in order of first occurrence, then increasing input and output up to the input. Each row contains the four port frequencies in phase then sign order, plus first. Divide integers by 10¹⁰.

## 1 · Recover the price including both moving partners

On each block take the nearest unitary by polar decomposition and solve U=exp(−iH). Use the supplied branch −.5 to 4 radians relative to r. In particular a phase just past π must retain the positive lift. Other lifts cannot in general be excluded by one count. For the registered comparison the relative diagonal electric term lies in [0,10/36], and at most two nontrivial disjoint exchanges each have norm π/2. This places the full generator in the stated interval.

Each [registered exchange](../../dynamics.py) contributes g(I−S), with S permuting the two transported reports. It annihilates the uniform vector, even if the partners are both occupied. Therefore the **row sum** W(x,y) of H gives the diagonal price relative to the reference. Take g independently from minus the off-diagonal entry exchanging (2,3) with (3,2). Subtracting phases of stay amplitudes would in general retain a contribution from the local rotations. The row sum works for the specified zero-row-sum kinetic terms. A different kinetic phase convention or a kinetic term acting on the uniform vector needs its own test.

Allow any additive prices u(x)+v(y) and an unknown price τⱼ per intervening cut j. For j=1,…,9 measure

    2τⱼ = W(j,j+1) + W(j+2,j−1) − W(j,j−1) − W(j+2,j+1).

The marginal prices cancel and cut j alone is crossed twice in excess. At cut 0 the crossing indicator is exactly 1[x=0]+1[y=0]. The last cut has the same ambiguity at 11. Changing either end price and subtracting the corresponding one-body prices leaves **every** generator in this inventory unchanged, hence every subsequent measurement. With free one-body terms nine is the exact number of distinguishable cuts on this guide.

Set the two ambiguous costs to zero by convention. Remove the inferred intervening sums from W. The 22 directed neighbour prices and (0,2) now determine all additive terms up to one constant. In the bipartite graph with left addresses for x and right addresses for y the neighbour edges form two paths, joined by (0,2). Thus 23 independent one-body terms and nine cut prices predict 132 entries, with 100 independent residuals. The reconstruction uses 32 entries of W at separations up to three. Their 28 nonreference blocks require 84 of the 206 amplitude comparisons. No block in this subset reaches separation above five.

## 2a · Predict transfers on fresh copies

Include the inferred price and measured g in both matchings, with the second contacts starting at 1,3,5,7,9. This assumes a common g and prices persisting to the next contact. On separate copies launch uniformly over the 36 addresses (2i,2j+1). After two continuing counts detect the normalized mode exp(ik(i−j))/6 on that aperture. The pitch k is in radians per two-holder cell. The two independently routed address registers have opposite changes of pitch from zero. This is a finite Fourier comparison with no closing link. Keep missed parity and other bins in the denominator. The table reports probabilities per launch.

**Calibrate both pitch registers independently of the flight.** Prepare the incoming and each outgoing analyser mode on separate copies. For each mark choose either the even or odd matching of adjacent cells with equal probability. At each paired set combine its two amplitudes as (left+z·right)/√2 and score the bright port, assigning half weight to unmatched endpoints. Use z=1,−i. The two brightnesses, doubled and reduced by one, are the real and imaginary parts of the adjacent-cell overlap. The five links give (5/6)exp(±ik), positive sign for the colour and negative for the lower. At π the signs coincide. The `pitch_ports` rows follow k=0,π/3,2π/3,π, colour first. This checks the prepared mode and analyser convention, assuming common reversible routing.

| Comparison | π/3 | 2π/3 | π | Missed parity |
|---|---:|---:|---:|---:|
| Registered prediction and reading | .00231273 | .00191198 | .02495347 | .85089436 |
| One-body and exchange control, prediction and reading | .00304459 | .00143443 | .01908709 | .80132898 |
| Separation-seven control, prediction | .00231273 | .00191198 | .02495347 | .85089436 |
| Separation-seven control, reading | .00276941 | .00217162 | .02474625 | .85212322 |

The first control adds .12 sin(x+1)+.09 cos(2y) to the diagonal and reduces every exchange by 10%. The second adds .08 radian per count only when |x−y|=7. The latter is identically invisible on the calibration blocks. It leaves all nine recovered local prices unchanged. Both controls are changes to the calculation solely for discrimination.

**A separate comparison of the interaction.** Use all 206 amplitude comparisons to reconstruct W. Evaluate its real matrix element from the input aperture to each outgoing pitch, dividing by the corresponding matrix element of distance,

    τ(k) = −meanᵢⱼ[cos(k(i−j)) W(2i,2j+1)] / [(2/sin²(k/2)−1)/6].

This ratio is a real cosine projection. It does not determine the complex scattering amplitude.

The [finite kernel](../threshold_readout/pair_vertex.md#separating-the-contact-and-the-distance-term) follows from the symmetric part of |2(i−j)−1|. Each nonzero pitch cancels arbitrary additive one-body prices. All three τ(k) and all nine τⱼ are .02777778 in the registered and first control arms. The separation-seven term gives **.03539683, .01177778, .04111111** and a maximum price residual .08. This is a positive test of sensitivity to a change outside the short calibration. A nonconstant projection can also result from nonuniform cut costs. Compare all nine cuts and the residuals before interpreting it.

## Resolution and scope

Let every probability error including rounding be at most ε=10⁻⁹, with exact settings, block support and branch. Each complex entry costs 2√2 ε. For blocks of size at most four the Frobenius error is at most 8√2 ε. Nearest-unitary projection can at most double it. In the two eigenbases of the true and reconstructed generators, each difference of eigenvalues costs at most 2.25/sin(2.25) times its unit-circle chord over the allowed arc. Summing squares weighted by the squared basis overlaps gives the same bound on the Frobenius norms. Thus g costs at most 66ε and each W at most 132ε. Every inferred cut costs 264ε and each τ(k) at most 792ε.

The [matrix-unit check](test_cut_vertex.py) gives maximum absolute row sums 33 for price reconstruction and 34 for its residual. A two-count probability error under the forecast hypotheses is below 10⁻⁵ including readout. Bound it by twice 33·132ε for the diagonal terms plus 2·8·66ε for eight exchange opportunities and allow 2ε for reporting. This uses the unitary integral bound per step and telescoping the two steps. The smallest failed transfer comparison exceeds .0002. These are design tolerances on calculated probabilities.

The native diagonal is a fixed sum of squared cut readings. Between opposite charges each cut changes from square one to four, so the recovered slope is 3χ with χ=1/108 on the registered law. This finite interaction is observable separately from the motion on the chosen branch. Its constant strength gives no running or onset. A longer-scale response after other degrees of freedom are left unobserved is still possible. The comparison supplies neither a physical length per cell nor an identification of a lightest charged mode setting such an onset.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.cut_vertex"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_cut_vertex"
~~~
