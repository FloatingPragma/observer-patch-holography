# Can the strict product calibrate a different encounter?

**2a · Four charge rates on the released pair predict a positive at a
different terminal with probability .249880716.** A linear interpolation
of the electric prices fits every pair visit and fails that prediction.

[Computed rates](transfer.json) · [Reader](transfer.py) ·
[Interval and reaction checks](test_transfer.py)

**2b · What is shared.** The two tests use the seven receivers' records
in the [v5 reconstruction](../world/README.md), Level 202 job
`20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
They share the registered layer rule. They have different holders,
preparations and local clocks. Transferring the same exposure per matched
visit is a hypothesis of the comparison. The archive supplies no
continuing visits or common proper duration.

## One holder calibrates the two coefficients

Use the [whole two-home component](../row_04/COMPONENT.md), 1565594281
and 1565594283. The public load and +4 guard passes on the archived
orientation, with a 5 on the left. For calibration use **fresh primary
copies**, keeping both possible strict products. The guard succeeds on
$S=1/8$ of attempts. The [appointment control](../row_04/APPOINTMENT.md)
checks local eligibility separately. Starting the repeated contact,
holding the exterior and making terminal readings are supplied.

On each copy ask 283 only at the chosen continuing visit. Count failed
guards as zero. Its two possible arriving charges have different total
pair charges, so even a coherent orientation has no cross term here.

| Charge at 283 in thirds | Jump $j$ | $H_j(1)$ | $H_j(2)$ |
|---|---:|---:|---:|
| 0 | 1 | .03124976698 | .06249782836 |
| −3 | 4 | .03119039158 | .06194594534 |

For exchange $g(I-S_{\rm swap})$ and price $\chi E^2$, the link changes
from 0 to $j$. With $w_j^2=g^2+j^4\chi^2/4$, the charge rate is
$H_j(n)=\lambda_j (g/w_j)^2\sin^2(nw_j)$. Each orientation here weighs
$1/16$. The inversion only needs nonzero unchanged weights. On the
short branch $0<w_j<\pi/2$,

$$
r_j=\frac{H_j(2)}{4H_j(1)},\quad w_j=\arccos\sqrt{r_j},\quad
g^2=\frac{256w_1^2-w_4^2}{255},\qquad
\chi^2=\frac{4(w_4^2-w_1^2)}{255}.
$$

This gives magnitudes $\pi/4$ and $1/108$ in phase units per matched
visit, the second per squared third. These readings leave signs open.

## A held test at a new field

Use the [four-home encounter](REACTION.md) from 1557806848 to
1557806862, without its pair calibration or extra phase detector.
Half the preparation weight is 4444. On the other half the first two
contacts act on the alternating positive triple by phases only. At
the third, the last cut can go from 3 to −1, giving half the price
difference $4\chi$. With $z^2=g^2+16\chi^2$, the right holder's
positive rate is $(g\sin z/z)^2/2$. Direct release gives .249880716.
The alternative price $\chi\max(|E|,5|E|-4)$ agrees at 0, 1 and 4,
but prices 3 at $11\chi$. Replacing $4\chi$ by $5\chi$ gives .249813638.

With each calibration rate within $2\times10^{-6}$ of its ideal value,
the predicted intervals lie inside [.249853,.249909] and
[.249784,.249843]. Even expanding each by the same terminal tolerance
leaves a gap. For positive coefficients on this arc the probability
increases in $g$ and decreases in half the price difference, since
$g/z$ and $\sin z$ increase with $g$, and $\sin z/z$ decreases with $z$.
The extremes therefore occur at opposite corners in $w_1,w_4$.
The tests enclose both with interval arithmetic. No sampling is claimed.

## Why exact uniqueness needs a precision caveat

For the exact v5 rates the known total $S=\lambda_1+\lambda_4$ removes
even the short-branch restriction on magnitudes. Set
$X_j=H_j(1)/(1-r_j)$. Substituting the two frequency equations gives
$w_4^2/w_1^2=(256S-255X_1)/(S+255X_4)$. Thus any exact alternative
frequencies multiply both by the same positive number. They must also
be $\epsilon_j w_j+k_j\pi$ with signs $\epsilon_j$ and integers $k_j$.
For the registered values, putting $u=(54\pi)^{-2}$ forces

$$
\frac{4k_1}{\sqrt{1+u}}-\frac{4k_4}{\sqrt{1+256u}}
=\epsilon_4-\epsilon_1 .
$$

If the right side is nonzero, clearing roots by squaring twice gives
a polynomial of degree four in $u$ with nonzero leading coefficient.
This contradicts transcendence of $\pi$. For equal signs, squaring
once forces both integers to vanish by the same argument. Yet multiplying
both calibrated coefficients by $1+46151\pi/w_1$ changes the four
rates by less than $1.2\times10^{-6}$ and predicts **.27439**.
The finite precision intervals require the stated branch.

**Mass limit.** A term $\xi q$ per stock is common to the two orders
within either calibration channel. The receiver cannot see its relative
phase between channels. On the neutral quartet the term vanishes. The
[reaction rank test](REACTION.md)
shows how the same term shifts the assigned nine's N minus P price by
$-3\xi$ per matched count. This is a transfer of interaction magnitudes.
There is no new bound state, binding threshold or absolute mass scale.

From RER run
`python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.baryons.transfer`.
