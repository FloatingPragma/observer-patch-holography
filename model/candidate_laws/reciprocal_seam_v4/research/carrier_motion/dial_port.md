# Measuring a moving survey from one home

**2a · What comes back?** On the [seven-site release](axis_words.md) at entry 1235, either holder 1370899760 (site 7) or 1370901816 (site 1) can use its own returned colour signs. No remote position table, destination filter or sample of far-end words enters the inversion. The controls at the other contacts still need matched appointments, a shared chart and the reversible booked service. Only the bracket angle \(\pi\) is used.

**2b · What agrees?** Both homes separately recover the same six directed edges, up to an overall orthogonal transformation, and all 21 squared material ranges. The signed material survey includes a third axis. Six further signs per date give the seven moving probabilities. The positions concern the matched dates of the [reference clock](cell_clock.md). A proper light range and variation of the marker geometry require independent tests.

[Calculated means](dial_port.json) · [Reader and direct pulse check](dial_port.py) · [Tests](test_dial_port.py) · [Lean identities](DialPort.lean)

## Motion without a pooled destination detector

At the chosen end of a link apply the two booked \(\pi\) pulses at an antipodal pair \(a\). Together these give the half-turn \(C_a=2n_an_a^\top-I\) on colour and minus identity on weak. For two distinct axes the word \(C_b C_a\) fixes weak and has colour trace \(4(n_a\cdot n_b)^2-1=-1/5\). Bracket each active visit to the selected link with the same word and its inverse. Stays do nothing and reverse traversals cancel. Use the same circular preparation and signed analyser as [the scalar probe](cell_probe.py). Their mean is trace divided by three.

Launch the symmetric neutral preparation with the visitor at 7. Use separate copies for each link and each of writes 57, 60, 63, 66, 69. With \(c_e\) the far-side mass of a cut rooted at 7, the pooled sign is \(1-16c_e/15\). Subtracting outgoing masses from the incoming mass at each site gives the whole law. The root receives mass one. Six comparisons are minimal among scalar linear readings for arbitrary distributions on seven sites.

Switch the brackets off at the appointment. On this copy ask for presence at home after each further three-write period. At the first yes read the colour there. Score zero after 1024 misses. The waiting period is part of the detector, distinct from the motion interval being inferred.

Write \(A=(I-P)U\) with presence projector \(P\) and period \(U\). The summed effects of \(PUA^j\) for \(0\le j<1024\) telescope to \(I-(A^{1024})^*A^{1024}\). The unmarked evolution and presence act trivially on colour. Thus the lost signed mean is bounded by \(\|A^{1024}\|^2\) even when colour and position are correlated. The [enclosed period](axis_words.py) has 280 real rows and denominator \(L=2^{50}\). Its initial error in numerator units is at most 280. Update the bound under each rounded square by \(r\mapsto2r+\lceil r^2/L\rceil+280\), using exact contraction. After ten squares add the final error to the integer Frobenius norm rounded up before dividing by \(L\) and squaring. The certified loss is at most \(8\,10^{-12}\) at 7 and \(10^{-12}\) at 1 for every input on this sector. The reader also sums all 1024 first-hit outcomes directly on the symmetric launch. Maximum site error against unmonitored motion is below \(7\,10^{-13}\).

## Directions without reporting where the visitor went

Use separate releases. Keep a home detection at write 57. The calculated probabilities of this preparation are .306315 at 7 and .011934 at 1. Mark link \(e\) for five periods, leave five unmarked, and mark \(f\) for five. At 72 and 87 resolve the respective local electric cuts and discard the outcomes. The [tree cut equations](cell_field.md) identify these binary measurements. At 102 read the home sign or score zero on a miss. The detector uses the ends at 1, 3, 5 when reporting to 7 and their peers when reporting to 1.

At port \(p\) use its registered cyclic permutation of the five other axes \(a_i\). Draw uniformly from the fifteen ordered pairs \((a_i,p),(a_i,a_{i+1}),(a_i,a_{i-2})\). For settings \(0,+,-\) use identity, the chosen word or its inverse. Keep the cut interventions in all nine combinations. The vertex permutation is a local lookup. No vertex rotation is applied during a bracket.

The even average of the two active choices is \(-I/15\). All unordered distinct axes occur once, and summing over both orders uses \(\sum C_a=-2I\) and \(C_a^2=I\). The odd part is \(\kappa[n_p]_\times\), where \(\kappa=8(\sin(2\pi/5)+\sin(\pi/5))/(15\sqrt5)\). To see this, each skew part has axial vector \(2(n_a\cdot n_b)n_a\times n_b\). Only the parallel component survives cyclic averaging. The two nonzero terms have transverse radius squared \(4/5\) and dots \(1/\sqrt5,-1/\sqrt5\).

For the nine home means \(S\), take \(u=(-1,1/2,1/2)\), \(v=(0,1/2,-1/2)\). Let \(s_e\) denote edge orientation away from home. Both contrasts cancel all classes except the one where both marks survive and the visitor returns. Its unknown weight \(m\) cancels in the ratio of

\[
 uSu^\top=(16/15)^2m,\qquad
 vSv^\top=(2\kappa^2/3)m\,s_es_f(n_e\cdot n_f).
\]

All weights exceed .0037. A direct insertion of the two brackets at 12 and 45 matches the home means within \(5\,10^{-13}\). Omitting both discarded measurements makes the even contrast negative at both homes. The forgotten measurements are essential to this comparison.

In edge order 12, 23, 34, 45, 56, 37 the six questions 12, 13, 14, 15, 24, 46 on **edge indices** give \(r,1,r,1,-r,-1\), \(r=1/\sqrt5\). All nine other signed dots agree independently. Exhausting \(12^5\) assignments with the first ray fixed shows that six individual dot questions are minimal on this pattern among independent assignments from the calibrated twelve rays.

## Precision and replay

The receipt gives deterministic expectations on the simulated follow-up. For a prospective \(2^{36}\) trials per mean the simultaneous allowance \(\epsilon=\sqrt{2\log(768/.001)/2^{36}}+10^{-10}\) covers the 330 means including rounding at the stated numerical allowance. The even and odd numerators cost \(4\epsilon,\epsilon\). At the calculated means, subtracting the norm of the entrywise error matrix from the least eigenvalue on 12, 23, 45 gives lower bounds .0669 and .0952 before snapping the dots. After discrete calibration, the third singular value of four mean displacements remains above .084, subtracting \(24(15/16)(\epsilon+8\,10^{-12})\) for six unit directions, two dates per difference and four differences.

Mounted release `20261203-electric-seams-v1`, campaign `20261213-v4-r13952-01`, seed 2026120202, Level 202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. From the research repository run

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.dial_port --mounted
.venv/bin/python -B -m pytest -q --runxfail -W error -o consider_namespace_packages=true "$k/test_dial_port.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/DialPort.lean")
```

Omit `--mounted` for retained inputs only.
