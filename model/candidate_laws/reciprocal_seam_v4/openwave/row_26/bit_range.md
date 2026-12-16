# Can a steady source hide more than one bit?

**Exactly one bit is possible when the complete exterior is fixed to the uniform reference at both appointments.** Changing the reference or releasing a moving source gives different answers. These statements concern the spectral entropy inferred from repeated local measurements. The [entropy of the recorded signs](sign_range.md) has smaller bounds on the steady family.

[Integer witnesses](bit_range.json) · [Rational verification](bit_range.py) · [Readout and polynomial checks](test_bit_range.py)

## 2a · What the observers can compare

Use [the four local reconstructions](shared_source.md) on the six named holders at entries 1235, 1544 and 21352. The manifest, continuing clocks and calibrated readers are the same. These are simulated follow-ups with supplied repeat preparations on the twenty three-upper words. The uniform reference gives equal weight to all twenty. On unprobed copies require steadiness under B=(23,45) followed by A=(12,34,56) and the **whole** exterior 1256 of that reference before B and separately before A. This condition concerns the joint probabilities for every exterior test at each appointment. It leaves correlations between earlier and later readings unconstrained.

Each of holders 2 through 5 can use six local letters at counts 0,1,3,4,5,7, together with one sign comparison on independent copies, to predict the full table. On the entire specified family,

    ln 10 ≤ S(123456) ≤ ln 20.

With complete holder algebras the same interval width holds for S(34 | 1256) by subtraction of the fixed exterior entropy. The upper endpoint requires the uniform reference. The two lower endpoints (I±U)/20 use the simultaneous letter complement U. For these three preparations the triple yes rates are .5, .7 and .3, with the same conserved exchange 4.8. Errors below .1 on that rate distinguish them within this list. On full-rank preparations the lower endpoint is approached only in a limit.

## 1 · Why the bound is sharp

1. The [steady exterior calculation](../row_23/neutral_balance.py) spans the matched differences with four independent Hermitian matrices Mᵢ. Write 20ρ = I + Σ zᵢ Mᵢ. The verifier checks that the matrices commute, so the eigenvalues are affine functions of z in a common basis.
2. Positivity on twenty integer vectors gives twenty necessary linear inequalities. The normals span four dimensions and have a strictly positive linear dependence. A recession direction must therefore pair to zero with every normal and vanish. Intersect every four independent equalities and check all remaining inequalities exactly. The resulting bounded outer region has 46 vertices. Some do give negative eigenvalues.
3. For p≥0 put r=1−10p and g(p)=p(r+r²/2+r³/3). Then −p ln(10p) ≥ g(p). For r<1 the derivative of the logarithmic remainder is r³/(1−r), so its minimum is zero at r=0. At p=0 use continuity. Since g″(p)=−10(1+r+4r²)<0 on the whole real line, the sum of g over the eigenvalues is strictly concave even on the larger region. This permits checking the polynomial on unphysical vertices without taking logarithms there.
4. With D=I−10ρ the polynomial sum is tr(6D−3D²−D³−2D⁴)/60. The verifier divides by 120 in real coordinates where every eigenvalue occurs twice. The exact sums are greater than .070 at 44 vertices and zero at just the two complement examples. Thus S−ln 10 is nonnegative on physical preparations, with equality only there. The uniform preparation maximizes entropy on twenty alternatives.

The stored integer vectors suffice to repeat the proof. A numerical eigenbasis was used only to find them. Recheck from RER with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.bit_range`.

## 2b · Which condition matters for gravity?

* **Relax the reference.** Two [steady preparations with the same exterior](exterior_pair.md) exceed one bit by .23099 nats. A control exceeds it by .02201 nats with all exchange and pressure readings unchanged.
* **Relax steadiness.** A [moving preparation](moving_ceiling.md) differs from the uniform reference by 1.4 bits with equal exterior through two writes. A third write exposes it.
* **Change the record.** Even the [complete sign strings](sign_range.md) at the two appointments on independent copies give an entropy range bounded by .57037 nats on the original family.

A one-bit strict threshold therefore requires specifying the comparison. None of these widths supplies a physical volume or a ceiling on the entropy outside an independently identified ball. The [conditional area test](exterior_pair.md#2b--what-a-one-bit-bound-would-imply) specifies what a measured surplus could establish.
