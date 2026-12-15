# Can the measured exchange predict a moving bound pair?

**Yes, for a prepared symmetric pair of colour marks.** The contact predicts a phase below the two-free-wave continuum at the same pitch. A finite packet then fails a stronger test of independent propagation, one that allows any mixture of pitches, branches and correlations. Changing only the relative sign of the two colour orders restores free propagation. After six writes the close-pair rates are .828 and .272.

[Means](pair_pole.json) · [Launch and readout](pair_pole.py) · [Integer check](test_pair_pole.py) · [Contact comparison](../row_23/mixed_probe.md) · [Earlier travelling groups](../../research/strings/README.md)

## 1 · From scattering to the bound branch

Use the same independently measured single-colour spinor u and its cell multiplier z, continuing the **rational formula** for z, not conjugating a complex argument. Let the real centre parameter be x. In the symmetric channel the exchange coefficient (d−i)/(d+i) vanishes at difference d=i, equivalently its inverse has a pole. The two arguments x+i/2 and x−i/2 leave just one ordered product. This prediction uses the registered contact equation over the family. Data at three real pitches alone would allow other analytic continuations.

For sites i<j let m,n be their cell indices starting at zero. For either colour order 23,32 take the same amplitude

    w(i,j) = Z^(m−1) r^(n−m) u^(i mod 2) v^(j mod 2),
    u=(x−1/2+i)/(x+1/2),     v=(x−1/2)/(x+1/2−i),
    Z=(x²−5/4+2ix)/(x²−5/4−2ix),     r=(x²−1/4)/(x²−5/4−2ix).

Here i in complex coefficients denotes the imaginary unit. Use |x|>√5/2. Then |r|<1, |Z|=1. The [contact identity](../row_23/mixed_probe.md#1--why-this-removes-the-travelling-phase) and the product of the two separate sweep phases give

    Λ = exp(−iΩ) = (x²+3/4−i)/(x²+3/4+i),
    K = arg Z,                 dΩ/dK = 4x/(4x²+5) cells per sweep.

The decaying mode is the two-member case of the [ordered construction](../../research/strings/README.md#compactness-and-normalizable-packets), here reached from a measured two-colour response. A pure pitch has infinite centre norm. For a smooth normalized packet supported on 6/5≤x≤3/2, integrate relatively normalized modes in K. Summing over the first cell by Fourier orthogonality leaves an average of relative laws. At each selected write the probability of at least 2L intervening sites is at most (2/5)^L, since the geometric ratio |r|² increases to 2/5 and the intermediate layer translates both arguments by one. The mean centre advances per sweep by the packet average of dΩ/dK, from differentiating Λ in this Fourier representation. These all-time statements concern the ideal repeating extension.

## 2a · A local check of the gap

Use the [same 24 holders and matched counts](../row_23/mixed_probe.md), including waits. These are simulated follow-ups with equal electric charges, zero internal flux and a fixed compensated exterior. Supply the normalized x=3/2 profile restricted to this guide, coherently superposed with the blank in equal amplitudes. At either 10,11 or 12,13 read the product of X₂+iY₂ on the left with X₃ on the right on fresh copies, using separate real settings. Count every result. The right-to-left tap ratio is (−4+3i)/5. At each tap the write-two to launch ratio is (4−3i)/5 and write six gives its cube. Ends cannot affect these means. The taps require a matched phase and relative gain. This gives K=2.498092 and Ω=.643501 radians per two writes.

A single at principal pitch k has angles ω(k) and π−ω(k), where ω=asin((1−cos k)/2) from the [one-mark update](../row_28/guide_current.md). On [0,π], ω is increasing and convex since its derivative is sin(k/2)/√(1+sin²(k/2)). With total pitch K modulo a turn, any two free angles sum into

    [E(K), 2π−E(K)],      E(K)=2ω(|K|/2).

Indeed the two absolute pitches sum to at least |K|, and taking the two high branches gives the reflected bound. At the taps E=.697846, leaving a gap above .054 radians. More generally set s=x²+3/4 and H=√(s²+1). Then sin(Ω/2)=1/H whereas sin(E/2)=[H−s+2]/(2H)>1/H. A moving spectral gap is compatible with other pitches overlapping in frequency. This is a bulk dispersion check on a truncated mode, not an eigenvalue claim for the finite box.

## Two comparisons on an actual finite packet

To address the spread in pitch, measure C, the real overlap with a joint right shift by one cell, and T, the real overlap with evolution through one sweep. Use the same repeating interior. For *any* two independent single propagators, even with an entangled launch, the commuting translation and evolution have a joint spectral distribution. The angular bound gives

    T ≤ mean cos E(K) ≤ h(C) = (1−C)/4 + √((1+C)/2)
                         ≤ 11/6 + 5C/4.

The square root is concave. Its tangent at √((1+C)/2)=1/6 gives the last line. This test uses two overlaps instead of a [separate sign calibration](pair_reference.md). It requires the two separate dispersions, phase zero and cell translation.

Use 32 holders with the same contacts A then B on alternating bonds. Supply x=5/4 and restrict both marks to 2 through 29. Multiply w by q(60−q), q=i+j−1, then normalize. On separate copies, coherently compare the shift or the sweep against a matched bypass. Read the bright bit with probability (1+C)/2 or (1+T)/2. These controlled comparisons and phase reference are supplied. One sweep and the shift both agree exactly with the repeating extension because both end cells start blank. In separate trials read just the two marked positions, without the bypass or any intermediate measurement. Compare the mean of (i+j)/4 and the fraction with j−i≤3.

| Colour sign | C | T | Free ceiling h(C) | Mean change by write six, cells | Close at 0 | Close at 2 | Close at 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| + | −.940601 | .674927 | .657485 | +1.3210 | .828638 | .828431 | .827875 |
| − | −.940601 | .170296 | .657485 | +1.0612 | .828638 | .828431 | .271870 |

Changing x to −5/4 in the positive arm reverses the mean displacement with the same close rates. The write-six results include finite boundaries. The two signs have identical launch positions and the same close rate even after the first sweep. The negative arm acquires −i on a doubly marked bond, precisely the determinant of the single turn, so it propagates as two antisymmetrized independent singles. The [integer replay](test_pair_pole.py) verifies W=T−11/6−5C/4 between .017345 and .017346 on the positive arm. Errors of .001 per bright probability cost at most .0045 in W. This is a resolution target for computed probabilities.

## What the two readings guarantee after release

On the repeating extension C,T are conserved. At the other origin use the next complete sweep in reverse layer order, which intertwines with the original through the first layer. The translation still commutes. Let A₊,B₊ and A₋,B₋ be the two positional updates and P_A,P_B the disjoint projectors onto the two marks sharing an active bond in that layer. Then

    B₊ A₊ − B₋ A₋ = (1+i)(P_B A₊ + B₋ P_A).

The terms in parentheses have orthogonal domains and ranges since each layer preserves its own contact subspace and P_A P_B=0. Their sum has norm one. Both input and output of the difference are supported at separations ≤3 because a single layer changes separation by at most two. Comparing with the free inequality on the same positional input proves, at every chosen write,

    Pr(j−i≤3) ≥ W/√2 > .0122.

This conservative inference even tolerates unknown colour parity with one 2 and one 3. Translation, the sweep and the close measurement commute with interchanging the two colours. The antisymmetric sector has nonpositive W. Thus the same lower bound holds for the joint probability of symmetry and closeness. With .001 errors on both bright rates it still exceeds .009. Inferring the extension's overlaps from finite data requires the stated blank end cells for those measurements. It rules out complete separation on that extension. The much larger measured rates and the stronger all-time packet bound have their own preparations and windows. These are separate terminal trials, without a claim of continuous monitoring. The control distinguishes an interaction without changing the law or the electric profile. No transferred energy scale, charged three-body threshold, proton or neutron identity follows.

Replay from the repository root with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_04.pair_pole` and the adjacent pytest module.
