# Timing a colour return by its phase

**V can resolve a sign reversal in 18 local writes.** A positive change of clock units, a clock offset or a common nonzero change of interference visibility cannot reverse this sign. The same fixed contacts reproduce it through material interference. A second experiment separates a dispersive delay from the frequency average.

[Simulated readings](return_fringe.json) · [Calculation](return_fringe.py) · [Checks](test_return_fringe.py)

## 2a · Three pulse settings at V

Use the [four-holder comparison](../row_26/return_clock.md) on I, G, H, V at 1549354418, 1549354373, 1549354375, 1549354372. Level 202 radius 3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive gives the registration. Transfer the three local colours from each [parity group](../row_26/blank_capacity.md) to fresh copies, V vacant, internal electric readings zero and exterior fixed. No earlier label goes to the detector. Repeat IG, GH, HV. A sweep uses three continuing writes at V, including waits.

At write 3 omit the vacancy question. On separate copies V uses three [booked](port_pulse.md) settings. Take +π/2 on port 0, −π/2 there, or +π/2 on both 0 and its opposite 3. Each quarter turn takes three signed π/6 bookings. Supply individual access between sweeps with matched holds, no extra relative electric phase and no record of V's occupancy. Ask whether V is vacant after each subsequent sweep. Stop on yes and retain coherence within no. Record X, the indicator for yes at sweep 2, and Y, the sweep of the first yes capped at 6, counting every timeout as 6.

For either reading take the three means in the listed order and form

    C(a,b,c) = 3/2 ((3a−b)/2 − c) + (3i/4)(b−a).

The X means are .17983299, .24020513, .23213880 in each group. The same trials give the Y means

| Preparation | Port 0 + | Port 0 − | Both + | Im(C(Y)/C(X)) |
|---|---:|---:|---:|---:|
| Selected | 4.84969429 | 4.61267541 | 4.64588823 | +.00604296 |
| Blank | 4.85996395 | 4.62302544 | 4.65531532 | +.00247434 |
| Remaining | 4.88050328 | 4.64372551 | 4.67416950 | −.00466291 |

**Why this calibration works.** The three occupied-colour matrices have traces 2+i, 2−i and 1+2i. Each leaves a vacancy untouched. The input and unpulsed detector are invariant under common colour rotations. Thus the contribution with V occupied on both sides of the probability uses only the rotation average of the conjugation by the pulse. This average fixes identity and multiplies the traceless part by \((|\operatorname{tr}U|^2-1)/8\), by irreducibility and the trace of conjugation. All three give 1/2. The vacant-vacant contribution also agrees. In the occupied-vacant cross term the averaged pulse is \((\operatorname{tr}U)I/3\). Each mean therefore equals one setting-independent term plus \(2\Re[(\operatorname{tr}U)C/3]\). Solving gives the formula above. Measuring occupancy at 3 and ignoring it would erase both cross terms.

For an independent check write one [native sweep](../../SPEC.md#the-local-comparison) as blocks (a,b;c,d), with V vacant first, all misses second. First-return amplitudes are \(A_1=a\), \(A_j=bd^{j-2}c\) for \(j\ge2\). With the question omitted at 3 the alternatives contributing to first yes at j are \(A_{j-1}a\) and \(A_j\). Thus

    C_j = tr[ρ (A_{j−1}a)† A_j],    C(X)=C₂,    C(Y)=−∑_{j=2}^5 (6−j) C_j .

Here ρ is the transferred triple in occupied order. The tests compare this reduction with actual port pulses on all 27 colour words. In particular \(C_2=-.12373780+.04527910i\) depends on just one pair swap as shown below. The [matched source](../row_26/matched_sources.md) has every pair fixed. Hence in the stated units the imaginary ratio is affine on its local direction with slope .06423523 per G switch probability, six times the group gap. It predicts +.0000594644 between the opposite-drive endpoints and zero on the BFA-only change. The larger group comparison need not itself be a global preparation. It predicts this reading on transferred copies. It does not identify the imaginary ratio with the [fixed-volume area target](../row_26/blank_capacity.md).

A shared nonzero complex factor on both cross terms cancels. Separate positive gains and additive offsets on X and Y within a preparation preserve the sign, including an affine clock change with the same timeout bin. With the tabulated calibration and errors ≤10⁻⁵ per raw mean, each complex error is ≤4.75×10⁻⁵ by the coefficients. The ratio error is below .0018 since the denominator exceeds .131 and the ratio modulus is below 3.94. This resolves the two group signs. It does not resolve the smaller held difference. Phase errors specific to a pulse, a change of clock rate within a trial or unknown miss-dependent losses require new controls.

## 2b · A frequency comparison with extra apparatus

Supply a coherent choice between starting now with phase ζ or one sweep later, equally weighted. Compensate storage and exterior phases. The [controlled comparison](../../SPEC.md#which-clock-and-which-order) is an extra instrument. At sweep 1 stop only on **early and vacant**. On the continuing branch the early component is away and the waiting one is at V. V can therefore uncompute the start bit by a vacancy-controlled flip. No other record may identify the branch. The live column is now \((I,ζc)^T/\sqrt2\). Continue ordinary sweeps and vacancy checks until first yes. Subtract the mean input slot 1/2 from the mean output sweep. The calculation caps the output at 514 and retains all trials.

| Delay in sweeps | ζ = 1 | −1 | i | −i |
|---|---:|---:|---:|---:|
| Selected | 3.520975 | 4.479025 | 5.060282 | 2.939718 |
| Remaining | 3.611052 | 4.388948 | 4.984288 | 3.015712 |

The exact uncapped answer is \(4+\Re(ζL)\), \(L=\operatorname{tr}[(I_3\otimesρ)d]\). Every block intertwines the corresponding copies of ρ because the input is uniform within permutation sectors. After sweep two the miss column is \((I+ζd)c/\sqrt2\). Sum survival probabilities using \(cc^\dagger =I-dd^\dagger \), so the sum of \(d^jcc^\dagger (d^\dagger )^j\) is I. The tail omitted at 514 costs at most \(6\|d^{512}\|^2<6\times10^{-18}\) sweeps by the [interval bound](../row_26/test_return_clock.py). Incoherent starts remove the entire ζ term.

In frequency language set \(x=e^{iω}\) and \(S=xa+x^2b(I-xd)^{-1}c\). Block unitarity gives \(S^\dagger S=I\) and the delay operator
\[
 -i S^\dagger \partial_ω S=I+c^\dagger (I-xd)^{-\dagger}(I-xd)^{-1}c .
\]
For example apply the sweep to \((I,xc' )^T\) with \(c'=(I-xd)^{-1}c\), obtaining \((S/x,c')^T\), and differentiate the preserved inner product. Tracing against ρ and cycling the factors gives 4 plus \(2\Re\sum_{j\ge1} x^j \operatorname{tr}[(I_3\otimesρ)d^j]\). The two start slots weight this by \(|ζ+x|^2/2\) under the uniform frequency integral, keeping only the first harmonic. The average stays four on every group.

**Check from one sweep.** Let l,r,h be the left-vacancy stay, right-vacancy stay and move entries of the exponential of −i times the matrix with diagonal \((g+1/108,g)\) and off-diagonal −g, \(g=π/4\). Write \(e=\exp(-i/108)\), \(T_{ij}=(I+iS_{ij})/(1+i)\) for an occupied swap turn, \(p=\langle T_{ij}\rangle=(1+i/3)/(1+i)\). For switch excess z the cycle mean is \(1/9-2z\). In one sweep a vacancy ending at its starting position cannot have moved. For starts at I, G, H respectively this gives

    L = e⁸ l (1/3 − 4i/9 − iz) + e⁵ lr p + e² lr p .

Also \(a=rT_{23}T_{12}\) and \(bc=h^2 e^2 T_{12}a\), using occupied slots numbered from 1. Thus the two-start second-bin harmonic (the coefficient of \(\Re ζ\) minus i times that of \(\Im ζ\)) is \(h^2 e^2|r|^2p\), and the earlier local \(C_2=h^2 e^2|r|^2\overline{rp}\). The tests independently evaluate the frequency integral and the bounded stopping experiment.

These shifts occur with the same local transfers and sampling times. They test a material return, without a flight of the free electric field. Inferring a light interval, area or gravitational clock change still needs an independent relation to an optical instrument and the surveyed region.

## Two independent entropy changes

Use the G columns of [the four measured drives](../row_26/two_units.py) at unit dial strength 1/6000. Before transfer average the order of the three occupied slots uniformly, as in [the two-door comparison](../row_26/two_doors.md). Retain every trial. This extra preparation preserves sector probabilities. It discards information within the mixed sector. The binary and ternary changes of symmetric, mixed and alternating weights are respectively (5,−4,−1)/18000 and (−20,40,−20)/54000. Both increase [unresolved entropy](../row_26/class_screen.md).

Take the imaginary part of the calibrated complex ratio in each experiment. The second uses the first harmonic across the four start phases of the delay, divided by the same harmonic of the second-bin frequency. Hold all settings and clock units fixed. Differentiate the ratio including its denominator. The latter moves on the binary drive.

| Drive | dZ | Local slope | Two-start slope |
|---|---:|---:|---:|
| Binary | ln(2)/6000 | −.0000409961 | −.000743511 |
| Ternary | ln(3)/6000 | +.0000356862 | +.000779174 |

The opposite signs persist for the measured plus-minus contrasts. Their magnitudes exceed .000070. Errors ≤10⁻⁸ per raw mean give complex errors ≤4.75×10⁻⁸. Both denominator moduli exceed .131 and both ratio moduli stay below 6.1, so each contrast costs less than .000006 in absolute error. This is a resolution requirement.

If both drives preserve proper volume and fixed-volume entropy balance holds, a single positive area gain requires the same sign and a slope ratio ln(3)/ln(2). Neither timing reading can supply it under any fixed affine calibration, even allowing reversed sign. Any differentiable combination with nonnegative partials and nonzero gradient still has the opposite signs. Signed combinations chosen using the target could fit both. These comparisons neither measure that volume nor rule out other clocks.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.return_fringe` from the repository root.
