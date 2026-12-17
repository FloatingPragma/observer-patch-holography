# OW-30 · Does the charge packet move at the predicted speed?

**2a · Yes, for two returns.** On the [same v5 guide](README.md#which-records-set-the-ruler)
the two packets move by **−.35059532 and +.35059532 cells per return**.
Both predictions hold on each of the first two intervals within
$10^{-12}$ in the nominal probabilities. The third misses by .00339.
No peak location enters the prediction.

[Preparation](packet.py) · [Home probabilities](packet.json) ·
[Independent calibration and checks](test_packet.py)

**2b · Ruler and clock.** Use the twelve [World origins](../world/frames.py)
in path order on Level 202 shot 0, `20261216-v5-r13952-02`, with manifest
digest in the receipt. As in [the action test](guide_action.md), pair two
echo-resolved links per cell and count three continuing writes including
waits per return. On separate fresh copies each home reports whether
its charge is negative at 1, 4, 7 or 10. Sum both homes in each cell, then
take the mean cell index. These are matched marginal measurements on the
supplied isolated route. No joint location read interrupts the free motion.

## A local check without a packet

Take the branch $X_dY_k v=e^{-i\omega}v$ in the
[original convention](README.md#how-the-single-site-decoder-works).
Let $P$ project on the even component. Only B moves charge between cells.
Since $Y'_k=-i[P,Y_k]$, differentiating the eigenvalue gives
$$
 v^\dagger(Y_k^\dagger P Y_k-P)v=\frac{d\omega}{dk}
 =p\frac{\sin k}{\sin\omega}.
$$
Launch this spinor at all six cells with the calibrated spatial phase.
At 1597150790, six times the rise in hit rate across B is the signed
current per unit cell population. At counts 1→2 and 4→5 the two rises
match the derivative independently computed from the [sharp and three-ray
probes](wave.py). For $k=.08,.31$ the speeds are .601920,.694137 at
$f=-1$ and .336905,.634695 at $f=0$. Negative gradients reverse them.
The propagating charge confirms the sign that a squared frequency alone
would lose.

## Make a finite packet

Use $f=-1$ so the adjusted first link has the interior price. Prepare
one 5 among eleven 4s, on the same held exterior. The six pitches are
$\pm\pi/6,\pm\pi/2,\pm5\pi/6$. Use the same branch at each pitch
with spinor and gauge supplied by the [contact calibration](guide_action.md).
Write $V$ for the six orthonormal launch columns immediately after A,
and $D=\mathrm{diag}(e^{-i\omega_k})$. Project a unit coefficient on
$+\pi/2$ or $-\pi/2$ onto the common kernel of the endpoint rows
(0 and 11) of $V$ and $VD$, then normalize. Supply the inverse first A
only at preparation. No later pulse acts.

To prove the prediction, extend the B pairing algebraically with a minus
sign on the hop across the missing end link. The six modes then form
one eigenbranch of this auxiliary return because $e^{6ik}=-1$. The
actual guide stays open. At each of the
first two B steps both inputs of this extra block are exactly zero by
construction, so the extension and the real open guide give identical
outputs. There is also zero current across the omitted link. Hence the
change of mean cell equals the total change of even probability across B.
The even projection is diagonal between distinct pitches by Fourier
orthogonality. The result is the weighted mean of the six group speeds,
weighted by the squared prepared coefficients. The preparation uses the calibrated action. The test separately
recomputes all six slopes from sharp and three-ray probes. Neither
calculation uses packet displacements. The endpoint constraint matrix has numerical rank four for
two steps and six for three, with smallest singular values .120 and .018.

* Copying the launch cell on an unread register preserves every initial
  home rate. It misses each of the first two displacements by over .075.
* At count 4 both directions give the same six cell probabilities within
  $10^{-12}$ but individual home rates differ by over .15. The next
  displacements are opposite. A cell histogram alone cannot forecast them.
* At 10 the positive and negative displacements from 7 are ±.347203.
  The boundary condition that made the prediction exact has expired.

The [numerical tolerance check](test_packet.py) propagates $10^{-9}$
absolute rate errors through the frame inversion and velocity formula.
It allows $60\times10^{-9}$ for displacement by summing both stops'
errors with seat weights 0,0,1,1 through 5,5.
Total error is below $6\times10^{-6}$ cells per return assuming exact
source weights, phasing, clock alignment and branch selection. The packet
is broadband. Only the separate cut test includes the small-gradient
regime. This supplies finite motion on a calibrated path, with neither
a massive continuum limit nor a 3D transport law inferred.

Run `python -m model.candidate_laws.reciprocal_seam_v5.openwave.row_30.packet`
and `python -m pytest model/candidate_laws/reciprocal_seam_v5/openwave/row_30`.
