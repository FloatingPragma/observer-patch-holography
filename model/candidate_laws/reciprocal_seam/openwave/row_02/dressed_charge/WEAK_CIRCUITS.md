# Can a charge arrive quietly enough to compare the two clocks?

**All 63 enlarged apertures admit a finite transfer with residual field work below $1.03\times10^{-18}$.** All 128 simulated clock comparisons, including the original face, recover the predicted stationary work difference. The largest programme needs 18,442 parked exchanges. Its peak field work exceeds 530. The stationary comparison alone cannot see an energy carried by the lower at both ends.

[Observer records and work bills](weak_circuits.json) · [Construction](weak_circuits.py) · [Independent replay](test_weak_circuits.py) · [Exact obstruction](../enclosure/transport/transfer/opening/README.md) · [Isolated inertia measurement](WEAK_SECTOR.md)

## What changes in the apparatus?

Use the enrolled contacts of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [opening receipt](../enclosure/transport/transfer/opening/readings.json) supplies the seven rims and areas, with the six bits selecting neighbours of the central face. Keep the unserved link across the ten-edge face closed. These are fresh simulations on those contacts.

Observer 1553777120 sends a weak lower via 1553777123 to the vacancy at 1553777122. Use one positive third at each of 1553776928, 1553777134 and 1553777042. Leave every other address vacant. Supply the aperture's own stationary electric gradient, zero magnetic means and c5 ground fluctuations. Compare both endpoint writes on each seam in mechanical replays. In coherent trials, keep the controller reversible and leave no intermediate route record. Book full exchanges with propagation parked. Local clock counts refer to the matched free field records of this apparatus.

The apparatus can now borrow a colour and restore it between field records. This changes the menu of the [ten-hop minimum](../enclosure/transport/transfer/bounds/README.md), which permits only the lower to move. To add one oriented circuit, place a vacancy and a colour on a chosen ring edge in rim order. Swap them, then transpose them back around the complementary path. A path transposition traverses every edge and reverses all except the last. It restores the intermediate stocks. The net write is one third on every oriented edge of the rim. Undo the placement. The placement writes cancel. Reversing the entire programme negates the circuit. The replay uses the native swap term on every type of exchange, checks each signed circuit at both endpoints and accounts for every repetition.

On the isolated face, two lower hops and a compensating circuit now give an **exact** quiet finish in 18 exchanges and zero free records. The peak is $13/36$ including the starting $7/36$. On every enlargement, the [denominator obstruction](../enclosure/transport/transfer/opening/README.md) still forbids exact cancellation even with these extra integer writes.

## Why arbitrarily small residuals are possible

Let $C$ contain the oriented face columns, $A$ the diagonal of areas and $G=C^TC$. Let $w$ be the two direct writes and put $x=G^{-1}C^Tw$. The change of stationary gradient is $w-Cx$. A direct delivery therefore adds $x$ to the transverse electric coordinates $q$ in $E=g+Cq$, with $g$ the current stationary gradient. One free record on $(q,B)$ has matrix $R$ given by

$$
 B'=B-A^{-1}Gq/3,\qquad q'=q+B'/3 .
$$

In the frame of the central delivery, two equal pulses $j$ counts before and after it contribute $(R^j+R^{-j})(a,0)$ for an integer circuit vector $a$. Negative powers only describe the comparison. The actual clock always advances. Since

$$
 R+R^{-1}=\operatorname{diag}(S,S),\qquad S=2I-A^{-1}G/9,
$$

the pair gives an electric pulse $P_j a$ with zero magnetic part in this frame, where $P_1=S$, $P_2=S^2-2I$ and $P_{j+1}=SP_j-P_{j-1}$ for $j\ge2$. Use $P_0=I$ for a single central pulse.

For every mask the programme solves and verifies the integer matrix identity
$$
 B_0+S B_1+(S^2-2I) B_2=I/3 .
$$
Here $B_i$ are coefficient matrices. Multiply by 324 and perform integer row and column operations on the three blocks to solve for their columns. Direct substitution checks the result independently of the solver. On 62 masks the first two blocks suffice. Masks 21 and 29 use all three.

This implements division of **any integer circuit pulse** by three with integer bookings. To repeat the division, apply the identity to each coefficient vector inside its existing pair. For $i,j>0$, $P_iP_j=P_{i+j}+P_{|i-j|}$ with twice the central pulse when $i=j$. No commutation of $B_i$ with $S$ is required. To reduce a large coefficient, move any part $a$ for which $Sa$ is integral down one order using $P_j a=P_{j-1}Sa-P_{j-2}a$ for $j\ge3$. At order two subtract $2a$ at the centre, and at order one place $Sa$ there directly. The column denominators of $S$ divide 18.

Round $-3^d x$ componentwise to integers. Divide that vector $d$ times. The uncompensated part $\epsilon$ has each component bounded by $1/(2\cdot3^d)$. Propagation from the middle to the last record preserves the quadratic
$$
 Q(E,B)=(E^TE+B^TAB-B^TC^TE/3)/36 .
$$
Thus the final field work above stationarity is exactly $\epsilon^TG\epsilon/36$. This tends to zero with $d$ for each fixed aperture, using at most $4d$ free records. This argument gives no uniform bound on the resources at intermediate exchanges.

## What the two observers read

Compare the transfer followed by $n$ counts with the same transfer after $n$ counts at the sender. Measure both control quadratures against the late arm. Both histories use the same supply pulses. Their common drive phase cancels. Put $\Delta V=(\|g_{\rm end}\|^2-\|g_{\rm start}\|^2)/36$. In the c5 ground preparation at advance $h=1/3$, diagonalize $A^{-1/2}GA^{-1/2}$ with eigenvalues $\lambda_l$. Write $q_l,b_l$ for the components of $A^{1/2}q,A^{1/2}B$ relative to the final gradient in these modes. Define
$$
 \cos\theta_l=1-h^2\lambda_l/2,\quad
 \Omega_l=\sqrt{\lambda_l(1-h^2\lambda_l/4)},\quad
 N_l=\frac{\lambda_l q_l^2+b_l^2-h\lambda_l q_lb_l}{36\Omega_l}.
$$
Each displaced ground mode has mean occupation $N_l$ by completing the square in the conserved quadratic, with action unit 18. During the extra wait it rotates by $n\theta_l$. Summing its Poisson weights against that phase gives the early arm's overlap with the late one,
$$
 z=\exp\left(-inh\Delta V+\sum_l N_l(e^{-in\theta_l}-1)\right).
$$
Rotation preserves each $N_l$, so the corrected arm may use the middle-frame residual $(\epsilon,0)$. For the changed update we use the final coordinates. Exact principal minors give $2A<G<9A$ throughout. Hence $\Omega_l>1$ and the residual phase error is at most the residual work. The calculation checks $|\Delta V|<1/4$ before decoding the counts, so the 9 and 27 count comparisons stay on the principal turn under this preparation and work model. An unknown extra price requires a corresponding branch bound.

Use $d=18$. In each pair of counts the probabilities of a plus are $(1+\Re z)/2$ and $(1-\Im z)/2$. The [receipt](weak_circuits.json) contains $2^{36}$ simulated attempts per axis, seed 79044661258203 plus the mask. Read the stationary difference from three times the argument of the two empirical signs taken as a complex number, divided by $n$. Use a signed radius $\sqrt{2\log(1024/.01)/2^{36}}$ on each axis. A union bound covers all 512 ordinary and control signs at 99% or better. The circumscribing disk gives the angular uncertainty by tangency. Add $10^{-12}$ radians for residual bias and numerical allowance. At 27 counts every interval lies within $3.8\times10^{-6}$ of the predicted value.

| Mask | Exchanges | Free records in transfer | Peak field work | Final excess work | Stationary prediction | 27-count reading |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 18 | 0 | 13/36 | 0 | 0 | −.00000291 to .00000286 |
| 1 | 1,796 | 36 | 53.492 | $1.27\times10^{-19}$ | −2/105 | −.01905077 to −.01904500 |
| 21 | 6,640 | 72 | 84.040 | $5.55\times10^{-19}$ | 0 | −.00000311 to .00000266 |
| 29 | 18,442 | 72 | 530.012 | $8.14\times10^{-19}$ | −103/13872 | −.00742787 to −.00742210 |
| 63 | 10,272 | 36 | 146.647 | $8.26\times10^{-19}$ | 944/144631 | .00652424 to .00653001 |

Peak includes the original stationary energy and every parked exchange. The replay updates $36Q$ by $d_s(2E_s-h(CB)_s)+d_s^2$ per signed write $d_s$ and checks the full quadratic after every block. An apparatus incapable of supplying that work or erasing its drive records cannot use the interference calculation.

Keep every exchange and change both field updates to $h=1/4$ with the corresponding ground. Geometry, alphabet, routes and reflection symmetry stay fixed. All enlarged apertures now leave over 14 field units. The measured contrast at both waits is below .397 in every enlarged control and above .9999 with the intended update. The isolated exact correction passes both. A separate [ordered displacement replay](test_weak_circuits.py) deliberately uses only two digits on five masks to resolve the phase and contrast of the leftover pulse. A receiver-only price of 1/12 is detectable. Adding the same price to the lower everywhere multiplies both arms by the same phase since exactly one lower is present at every free record.

The experiment resolves stationary work at finite precision even with the neighbouring faces open. It supplies neither a free momentum calibration nor a lepton family tag. In particular the [isolated translation reader](WEAK_SECTOR.md) has only one oscillator. Extending it requires accounting for the action on all the other field modes and any arm-dependent drive phases.

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_circuits` to regenerate the signed counts and work table.
