# Can a second set of taps share the local thermal clock?

**Three stops exclude one identification already on the blank.** Suppose
each window keeps its own tests and the first window advances by its
modular flow. No clock rate at the second window makes all the ordered
comparisons stationary. The same test fails on 320, 640 and 768 stops.

[Sign replay](thermal_transfer.py) · [Numbers](thermal_transfer.json) ·
[Checks](test_thermal_transfer.py) · [Local spectrum](../row_28/guide_spectrum.md)

## 2a · A blind time at the other taps

Use the two supplied 3,088-holder [colour guides](../row_28/guide_current.md).
Group A reads 1542…1545, B reads 1546…1549 on each path. At either
group prepare the same E,D pilots. Use fresh copies for each terminal X,Y
sign after j sweeps, two continuing records per sweep. Keep the common
phase convention. These are simulated probabilities with fixed exterior
and no source pulse. Multiply the two weighted replies as in the guide
test. The product for receiver a and sender b is the ordered comparison
H_ab(j). Reverse the order by H_ab(−j)=conj H_ba(j).

The associated launch group 4077605815 is on [Level 202 r13952](../slice202/receipts/level202-r13952/manifest.json),
release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The two paths and tap clocks are supplied follow-ups.

For indices 0…n−1 form matrices with entries H_ab(i−j). Write the local
blocks C_A,C_B and the A,B block H. At n=3 the two local first columns
are (1,−1/4−i/2,−1/8). Both transmissions give (0,0,(1−2i)/32).
The [dyadic calculation](test_thermal_transfer.py) checks these exactly.
Thus the only A test invisible to all B tests is the middle time e₁,
up to scaling. The first two stops alone had no transmission.

For C_A=S+iD set L=S⁻¹D. The finite modular action on these tests is
U(t)=Δ^(it) with Δ=C_A⁻¹ C_Aᵀ=(I+iL)⁻¹(I−iL), assuming positive C_A.
It is real and preserves C_A. If U(t)ᵀ H V(t)=H for all t and some
invertible V(t), U must preserve the blind line. Continuity and norm
preservation then fix e₁, so Δe₁=e₁ and Le₁=0. Instead
**Le₁=4(e₀−e₂)/9**. This excludes even arbitrary invertible actions
on B for this window. Either nonzero clock orientation gives the same
test.

## 2a · A joint clock works by mixing the taps

The six-test Gram matrix C splits on sum and difference into
C±=C_A±H. Both are positive by their leading minors 1, 11/16 and
375/1024 or 447/1024 respectively. Thus the same modular construction
on C preserves all six-test comparisons. In the two blocks
L±=(Re C±)⁻¹ Im C± has eigenvalues 0,±iω with ω²=4/7 or 404/851
respectively. The generator i log Δ is 2 atanh(ω)L±/ω by interpolation.
Writing a=A₀−A₂ and b=B₀−B₂, its derivative on the blind A₁ is

    1.127672848 a + .065663148 b.

Indeed L±e₁=16(e₀−e₂)/(36∓1). The larger factor and larger ω occur
together, making the b coefficient strictly positive. One additional
real B contrast suffices for this derivative. In the real covariance
norm, b+a/36 is orthogonal to every A test and has squared norm
1295/576. The minimum error of **any** A-only derivative is therefore
.098456715. At modular parameter 1/8 the real correlation with this
contrast is .017868571 instead of zero for every A-only shift.

These are weighted sums of the measured comparisons. Using the same
table to construct and evaluate the shift is a consistency check.
An independently implemented shift would have to reproduce the last
number on fresh copies. The combined action uses both groups' tests,
so it gives no autonomous motion of A's three recorded tests or elapsed
time per write.

**One sweep fails at every modular rate.** Give both groups the same
weights (1,−1/8,1) and call the combined test z. Direct multiplication
gives (Im C)z=0. Thus Δz=z and the joint action fixes z for every
parameter. Its real overlaps with A₀,A₁,A₂ are 15/16, −5/8, 15/16.
In particular a modular shift of A₁ must retain −5/8, while the next
native sweep gives 15/16. Since z has squared norm 125/32, the mismatch
in covariance norm is at least (25/16)/√(125/32)=√(5/8) by Cauchy–Schwarz.
This excludes direct identification of the two-write sweep with a shift
on this six-test space. A different window or clock can change the test.

## 2b · The longer windows

For this residual and its sensitivity bound, require a real B action
preserving its own covariance S_B=Re C_B. Only the exact three-stop
blind-line argument above excludes arbitrary invertible B actions.
Under the covariance assumption U preserves G=H S_B⁻¹ H*.
Differentiating gives Δ*G=GΔ via
exponentiation of (log Δ)*G=G log Δ. The Cayley formula therefore
requires LᵀG+GL=0. A constant complex gain of H only multiplies this
residual by a positive factor for nonzero gain. Changing clock origins
by the respective stationary flows cannot repair a failure.

The 01 entry is (7−i)/2592 at three stops. Its real part is −.0036091,
−.0035912 and −.0035881 at 320, 640 and 768 stops. As a positive control,
two copies with shared fraction H=C_A/4 and C_B=C_A preserve the joint
comparison under equal flows. This is a supplied comparison with nonzero
transmission. It need not describe a spatially separated path.

**Sensitivity.** Allow ε per sign probability, 10⁻⁷ on three stops or
10⁻¹² on longer windows. The two complex replies change by at most 4ε
and 4√2 ε, so each block changes in norm by at most η=10nε. The replay
checks the diagonal dominance margins of both real covariances exceed
f=.49 or .0016 respectively. The first two columns of L and S_B⁻¹ H*
each have norm below 1.6 and change by at most d=2.6η/(f−η) by the
linear equations. With ‖H‖<1.2 the residual entry changes by at most
2[1.2d(3.2+d)+η(1.6+d)²] < .00015. These are input sensitivities
around the numerical replays, assuming resolved local clocks.

**One sweep on the combined windows.** Now take S+iD to be the full
two-group Gram. Its modular action preserves S and commutes with S⁻¹D.
Hence Iⱼ=(D Aⱼ)ᵀ S⁻¹(D Aⱼ) must stay constant if a shift takes the
coordinate test Aⱼ to Aⱼ₊₁. Translation and reciprocal transmission
allow the same sum and difference split as at three stops. Average
the two block values. These are nominal differences Iⱼ₊₁−Iⱼ.

| Stops | Edge j=0 | Centre j=n/2 |
|---:|---:|---:|
| 320 | .120628 | −9.09·10⁻¹⁰ |
| 640 | .120327 | −5.8·10⁻¹¹ |
| 768 | .120276 | −2.8·10⁻¹¹ |

At 10⁻¹² per sign, each full matrix error is at most a=20n·10⁻¹².
The replay checks S above 10⁻⁴I and ‖S⁻¹D Aⱼ‖ below 4 numerically.
For x=D Aⱼ fix y=S⁻¹x at the reference. In the identity
xᵀS⁻¹x=2xᵀy−yᵀSy+(x−Sy)ᵀS⁻¹(x−Sy), perturb x,S only.
Each difference changes by at most 48a+50a²/(10⁻⁴−a) < 8·10⁻⁷.
This input bound resolves the edge failure. The centre differences lie
inside the allowance. Even exact equality there would be only one
necessary condition for a collective shift, with no local clock or
continuum identification.

A thermal spectrum on one window does not supply a stationary shared
reference for the [flight comparison](source_transfer.md). This test
allows the joint clock above, a different window, a continuum limit or
time-dependent transmission. It measures
no gravitational shift. In particular a [local probe phase](mark_phase.md)
can change at a fixed exchange angle.
