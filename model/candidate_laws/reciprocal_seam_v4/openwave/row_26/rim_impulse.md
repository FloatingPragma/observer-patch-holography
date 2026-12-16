# Does the rim score transfer momentum?

**The directed comparison changes by a factor of four, while the connected
sweep phase and the change of local free-field stress on this rim both
vanish.** These are three different questions about the [same two source
profiles](pair_rim.md).

## 2a · Which comparisons see the second pulse?

Teams A and B each use the E,D [signed guides](mark_limit.md), width
1/80, centred at 1/2 on the supplied scale $m_j=1/8+j/960$. Each team
shares a sign between its duplicate pairs and counts agreement on fresh
trials. The two teams prepare independently, with no contact between them.
Use the duplicate to resolve $h_j^2$ and one pair per team for the
following sweep comparison.

* With blank phase removed, each loaded pair has one-sweep overlap
  $z=c(1+a)$, $a=\langle B\Omega,F B\Omega\rangle$ in the notation of
  the guide action. Ordered signs give $-960\,\mathrm{Im}\,a=27.62439$.
  The two-team overlap is $z^2$ by independent evolution. Hence the
  connected phase (both minus either alone plus blank) is zero modulo
  $2\pi$. The same holds with both duplicates. Even the nonadditive
  sine score for one pair each, $-960\,\mathrm{Im}(z-1)^2=-0.158456$,
  stays fixed when the apparatus changes the separation or reverses it.
  Translating either tap train by whole sweeps preserves all its lags.
  The phase is predicted from the taps. A direct phase reading would
  require a calibrated bypass.
* In the [smooth scalar limit](compact_current.md), the conditional local
  displacement is proportional to the angular **mean of the signed
  profile**. At distance $r>1/80+|m-1/2|$ this integrates the entire
  odd pulse and is identically zero in a neighbourhood. Both sources
  satisfy this on the rim for $|m-1/2|\le8/960$.
  Their vacuum-subtracted local stress vanishes there even for known
  signs. Inside either pulse at radius 1/160 on the central slice the
  pressure is positive, one third the excess energy density.

## 2b · What would fix the sign?

For the supplied chart the score averages **squares before summing
directions**. At $X$ choose the nearest date to
$m-\nu\cdot(X-X_i)$. Integrate $2\pi m_j h_j^2$ and its product with
$\nu$ over uniform directions to get $U_i,J_i$. Each occupied date
bin lies fully inside the sampled interval. With $r_i=|X-X_i|$, direct
bin integration gives $U_i=E_i/r_i$ and
$D_i=\Delta J_i/\Delta m=E_i(X-X_i)/r_i^3$, where
$E_i=\pi\sum_j m_j h_j^2/960=13.81219330$. These D vectors are minus the gradients used in [the pair test](pair_rim.md). The two signs cancel in the product. This explains the nonzero
score on the empty shell. Reversing just B's direction labels preserves
its scalar score and sweep price and flips its vector.

Take A's rim of radius $R=1/32$, outward normal $n$, B at $d\hat z$.
For $4\pi\Sigma=D_A D_B^T+D_B D_A^T-I(D_A\cdot D_B)$,
$4\pi R^2\Sigma n=E_A D_B$. The negative outward flux score
$-\int\Sigma n\,dA$ points toward B by the harmonic mean value identity.
Its axial values at $d=1/16,1/8,-1/8$ are **48838.83, 12209.71,
−12209.71** in chart units. The [test](test_rim_impulse.py) uses 24
Gauss nodes with opposite azimuths. For positive $d$ the normalized
axial integrand has Legendre coefficients $(l+1)(R/d)^l$.
Exactness through degree 47 bounds relative truncation by
$2\sum_{l\ge48}(l+1)2^{-l}<8\times10^{-13}$.

With fixed directions, dates and blank calibration $c=0.87345937\ldots$,
agreement errors at most $5\times10^{-7}$ per bin give radial slope
error below 195. Use $h_j^2=2N^2(2p_j-1)/(\pi c^2)$, $N=960$,
selected dates below .67 and mean absolute direction cosine 1/2. The
flux error is below $R^2(28400+195)195<5450$ since both slope magnitudes
are below 14200. This is a required precision, with no sampling guarantee.

An independent test would record A's signed recoil over a calibrated
short interval with B on opposite sides, subtracting both single-source responses
and adding the blank once. Attraction, repulsion and independent guides
predict respectively a positive, negative and zero component toward B.
Using the score as an impulse rate requires an independently fixed
coupling and a momentum balance accounting for field storage. The
existing date assignments supply neither.
