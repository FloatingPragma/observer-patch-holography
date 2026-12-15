# Does the lowest charge line change the interaction between two mobile probes?

**A frequency-dependent transfer survives removal of repeated visits to both probes. Its zero and maximum are the same on all four electric preparations, although their lowest gaps differ almost ninefold.** Opening both arms to motion gives a separate test of the interaction. One receiver resolves all 49 independent mixed phases of a middle price on the eight-by-eight array. They vanish on this release. The comparison detects an extra price at one selected pitch and is blind to a linear price in separation.

[Probabilities](transfer_vertex.json) · [Propagation and reader](transfer_vertex.py) · [Checks](test_transfer_vertex.py) · [The earlier timing ambiguity](delayed_price.md)

## 2a · One charge detector, two transfer probes

Use the [Level 4 strict source and balanced exterior](../row_02/charged_pair/formation.md) and the [holding clock](../row_02/charged_pair/gap.md). Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups. Retain the eight lowers, eight vacancies, all fifteen prices, parked upper and compensating exterior. The packed cuts alternate f and −3−f, for f = −1, −2, 0, −3. The source, selected visits, reversible bookings, phase standard, alignment and repetitions are supplied.

One isolated 1951–1950 contact makes the packed and transferred alternatives interfere. Index the missing lower on the left by r and the new lower on the right by s, each 0…7 going outwards from the join. Book whole transpositions to send the changes to the two chosen input sites. They fix the packed word. After n continuing counts including waits, book independently chosen output sites back to the join. Keep the writes and no address mark. The two bookings and terminal readout are outside the count.

Ask 1950 for a lower after its [four pulses and final contact](../row_02/charged_pair/formation.md#read-the-return-at-1950). Compare the terminal probabilities with weights (1,−1,i,−i) and divide by the same comparison immediately after launch on the original sites. This reads the complex transfer amplitude relative to packed. The denominator magnitude exceeds .99. All attempts count, including second transfers. The receipt stores outputs by inputs with the four pulse probabilities in units of 10⁻¹⁰.

## 1 · Eliminate the unobserved placements

Repeat only the eight simultaneous within-cell contacts. Use 00 and 11 as input and output. The other accessible placements 01 and 10 have one change farther out. Measure the two-by-two return matrices Rₙ on separate copies, R₀=I. To remove paths that visited either probe earlier, form

    Fₙ = Rₙ − Σ₁≤ⱼ<ₙ Rₙ₋ⱼ Fⱼ,
    G(z) = Σₙ≥₀ zⁿRₙ,       V(z) = (I−G(z)⁻¹)/z = Σₙ≥₁ zⁿ⁻¹Fₙ.

This follows by splitting amplitudes at first return, with no actual intermediate read. Use |z|<1 for G and take the radial limit for V. At z=exp(iω) the analysis pitch is set by the recorded delays. The denominator of a pole in G need not enter V.

From the [independent exchange rotation](turn_scale.md) g and the measured packed-to-lowest gap Δ take w=g+Δ/2, T=g² sin²(w)/w² and q=exp(−2ig). In the ordered positions 0,1 of either change the registration gives the one-count turn, up to a scalar,

    W = [ a       i√T ],      a=cos w + i d sin(w)/w,
        [ i√T     a*  ]       d=(2f+3)/72.

Indeed the [electric increment](../row_02/charged_pair/formation.md) relative to packed is −2d+2d([r odd]+[s odd]). On these four placements the constant cancels the two diagonal electric means. The two changes give U=q W⊗W. The eigenprices are −Δ, 2g, 2g, 4g+Δ. The lowest line has nonzero projection on both probes, so G has a pole at z=exp(−iΔ).

Only the symmetric combination of 01,10 couples to either probe. Its amplitude to remain there is q(1−2T). The direct 00→11 amplitude is −qT and the two-step amplitude through the hidden combination is −2q²T(1−T). Thus

    V₁₁,₀₀(z) = −qT (1+zq) / (1−(1−2T)zq).

At nominal g=π/4 the predicted magnitudes are as follows. Four measured stops reproduce every entry to within 2×10⁻⁹ before display rounding.

| f | Δ per count | ω=−π/2 | ω=0 | ω=+π/2 |
|---|---:|---:|---:|---:|
| −1,−2 | .00024559 | 0 | .70705933 | 1 |
| 0,−3 | .00220893 | 0 | .70667967 | 1 |

The assembly is sensitive to the measured charged gap through T. The zero and maximum follow the exchange clock. The response is smooth through the low line. Parking all exchanges kills the off-diagonal transfer. Including the two hidden placements among the probes instead gives V=U at every frequency. The charge-transfer probes bypass the [selection rule for a diagonal electric probe](threshold_split.md). They do not establish a running electric coefficient.

## 2a · A comparison that retains every intermediate separation

Now release both arms on the [two alternating visits](../row_02/charged_pair/formation.md) for five sweeps, hold only electric prices for **one** count, then repeat the five sweeps. The total is 21 matched counts. The join exchange remains isolated. Measure from (a,0) to (0,j), obtaining Mⱼₐ. On other copies measure from (a,0) to (i,0) after the first five sweeps for the calibration matrix Bᵢₐ. All indices run from 0 to 7.

Each arm changes only its own links. The price increment above is a sum of separate prices at **every** separation. The two simultaneous motions therefore factor at every visit, even across different cells. With the outward ordering they use the same five-sweep unitary L up to phase. This follows from the identical charges of the exchanged lower, the identical imbalance on either side in outward order and the same visit ordering. Put the entire relative phase at the middle count into the array Dᵣₛ. Allow an arbitrary unknown diagonal price there. Up to common phases,

    B = L₀₀ L,     M = L diag(L·₀) Dᵀ diag(L₀·) L.

Consequently **rank M = rank D** whenever all entries of L's first row and first column are nonzero. Even unequal arm unitaries give this rank test if the corresponding two supports are full. Nonzero complex gains attached separately to each input and each output preserve the rank. A filter that depends jointly on the two settings could invalidate the test.

Normalize B by its Frobenius norm divided by √8 to recover L up to a common phase. Undo the outer factors and diagonal multipliers in M. On each cell report

    Pᵣₛ = −arg(Dᵣₛ D₀₀ conjugate(Dᵣ₀ D₀ₛ)).

Seven by seven free entries remain, all insensitive to arbitrary separate prices. No mixed phase survives exactly when D has rank one. The holding gap fixes neither arm's absolute energy. It is unnecessary here.

| Price added at the middle count | Second singular value of M | Largest abs P |
|---|---:|---:|
| None | <3×10⁻¹⁰ | <5×10⁻⁹ |
| (1+r+s)/108 | <3×10⁻¹⁰ | <5×10⁻⁹ |
| cos(π(r+s)/2)/108 | .004246… to .004271 | .03703704 |

The last two are changed-price controls. A linear potential across the join splits into separate arm terms. Even its slope is invisible to this comparison. Conversely, for a price J(1+r+s), vanishing mixed phases imply every adjacent second difference of J vanishes modulo 2π. This follows by differencing the four neighbouring entries of P. Thus apart from aliases the blind prices in this separation class are exactly affine. The result covers distances 1…15 on this guide.

At nonzero grid pitch k take the mean of Pᵣₛ exp(−ik(r+s)). On the short branch this discards every separate price. Of k=π/4, π/2, 3π/4 only the middle pitch in the last control gives a signal, 1/216 within 3×10⁻¹⁰. These pitches are in the address register. There is no periodic physical link or identification of this pitch with spacetime momentum.

**A two-count version.** Use only the first cell on each side, one count before and one after a possible extra phase. The same crossed comparison gives |det M|=2T(1−T)|sin(λ/2)|, where λ is the single mixed phase. This follows by multiplying determinants. With 1/108 added only at 11 after each turn the one-count determinant vanishes and the two-count value exceeds .00231. The final phase is only a row gain. A repeatable disturbance between the two turns could imitate an interaction.

## Resolution and scope

Allow 10⁻⁹ absolute error per terminal probability, exact controls and matched copies. Each normalized amplitude costs less than 6×10⁻⁹ including its reference. For the two probes write ε=12×10⁻⁹ for the matrix error in R. The first-return matrices are contractions since they propagate through orthogonal projections. The recurrence bounds the error in Fₙ by nε plus (1+ε) times the sum of earlier errors, giving less than 27ε for all four errors combined. The remaining series contributes below 1.2×10⁻¹⁰ since |1−2T|<.000605. The [rotation interval](turn_scale.md) and [gap intervals](../row_02/charged_pair/gap.json) give errors below 1.4×10⁻⁷ in q and 1.6×10⁻⁷ in T by |sinc′|≤1/2. Inserting them in V costs below 10⁻⁶ since the denominator exceeds .999. This assumes the stated rotation search range and common count calibration.

For eight sites put e=48×10⁻⁹ for each matrix error. The second singular value changes by at most e. The measured Frobenius normalization exceeds .264 and changes by at most e, so recovered L costs below 8e in operator norm. The product of the smallest first-row and first-column magnitudes exceeds .040 including this allowance. In the exact comparison ‖M‖≤1. In L† M L† each entry therefore costs below 18e and has true magnitude above .040. Diagonal factors cancel in P, so its error is bounded by 4 asin(18e/.040)<.000087 radians on the tested branches. This separates the control at the stated accuracy, with no sampling claim. The rank test allows unknown nonzero gains for exact data. Numerical inversion needs calibrated gains.

The measured exclusion concerns a diagonal price inserted at one specified stop with otherwise independently calibrated propagation. The native factorization holds throughout the isolated single-transfer flight. Repeated transfers across the join, a responding exterior, a common interaction during the calibration itself and other stocks are outside this inversion. No lowest free charge of the full law or onset of intrinsic running follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.transfer_vertex"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_transfer_vertex"
~~~
