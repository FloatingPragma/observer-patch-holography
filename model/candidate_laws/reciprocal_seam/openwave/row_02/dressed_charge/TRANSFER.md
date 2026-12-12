# Which energy appears in the charge comparison?

The rank-49 comparison supplies two alternatives with the **same load at every active site**. They have a stationary energy difference of **0.55127013** in the specified meter. A four-phase detector on a second implementation gives **0.55099 to 0.55160**. Its counts are seeded draws. The calculation of the line and the power bound for the ideal detector include all three field modes at unlimited occupation.

## Preparation and clock

Use the [compensated Level 202 contact](CONJUGATE.md) of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Prefix the addresses below by 155780. The original observation supplies the enrolled chart and strict contact. On a replica, $W=(6150,6151)$ and $V=(6169,6171)$ retain their weak labels and compare their outward fluxes. The other ten sites have the same assignments in all arms. The reference has one upper and one lower at each contact. The two orders at each contact may exchange.

| Sector and one ordering | W | V | Electric excess charges at W, V | Lowest combined reading at unit gain |
|---|---|---|---|---:|
| Reference R | U,L | L,U | 0, 0 | 0.4716056831 |
| Loaded pair P | D,L | vacancy,U | $-e,+e$ | 17.0228758170 |
| Four singles S | L,L | U,U | $-e,+e$ | 1.0228758170 |

The combined generator uses one neutral exchange radian per time unit and one field step per $h=1/3$ units. The observer at 6150 counts the booked comparisons against the neutral hand. Apply the longitudinal energy $E^2/36$, the positive free-mode frequencies $\nu_j=\theta_j/h$, and the two contact terms $8(n_i-n_j)^2+J(I-S_{ij})/2$. Here $n$ counts stock load and $S$ exchanges the two labels with their full electric translation. The exposures, gain, coherent clock control and common action unit are apparatus choices. No idle primary service supplies those exposures. This meter uses the rotation generator. The independent [outgoing field meter](CONJUGATE.md) uses $\Omega_j=\sin\theta_j/h$ per quantum.

The charge at each site of P is unchanged by either local exchange. Even exchange parity at both contacts gives its lowest line. A sharp ordering has weight $1/4$ on that line. S has two identical labels per contact. Its exchanges leave each word fixed. Both sectors have the same electric field minimum $313/306$ and differ by exactly 16 in contact loading. Both hold the two signed regional excesses for any exposure. The table concerns stationary lines. The sharp R comparison has an extra unit of mean exchange energy at unit gain.

## Isolating the reference line

In either active R contact a forward lower crossing translates all three oscillator modes by a real vector $z$. The [field normalization](RELEASE.md) fixes both vectors. Index the lower on the first or second site by $i,j=0,1$. Translate the four field frames by
$$
c_{ij}=(1/2-i)z_W+(1/2-j)z_V.
$$
The field term in the common frame is $\sum_k\nu_k(a_k-c_{ij,k})^\dagger(a_k-c_{ij,k})$. The word-changing part becomes $J(I-X_W)/2+J(I-X_V)/2$. The four static costs are $67/144,71/153,71/153,67/144$. This change of coordinates leaves receiver probabilities intact.

For each oscillator $(a-c)^\dagger(a-c)\ge N/2-|c|^2$ by completing the square. Min-max bounds the second line from below by
$$
\min V-\max_{ij}\sum_k\nu_k c_{ij,k}^2+\min(J,\min\nu/2).
$$
It exceeds 0.939 at both gains. The uniform four-word vector with the common oscillator vacuum has mean below 0.49. Positivity gives a ground lower bound above 0.46. The [line calculation](pair.py) retains total occupation through nine for the trial vector. The residual includes all leakage to degree ten, the only missing shell reached by the linear term. Its norm is below $10^{-10}$ at either gain. The second-line bound isolates the eigenvalue and bounds the state angle by residual over distance to that bound. The numerical estimates use floating point. [Gap, weights and trial errors](pair.json)

## The return bit

Start in sharp P with the three-mode vacuum about its static field. Follow the [eleven comparisons](conjugate.json), including a field step at each. Retain the strict write coherently. For either coin the two amplitudes are $+1/2$ and $-1/2$ with identical contrast. The coherent output has the normalized form
$$
(|R,\alpha\rangle-|S,\beta\rangle)/\sqrt2
$$
up to known branch phases and a common collar. The phases cancel against the preparation adjoint. A resolved branch record destroys this comparison. The receiver who measures radiation uses separate preparations.

Let $A_R(n)$ and $A_S(n)$ be the return amplitudes of these particular words and outgoing waves after $n$ simultaneous exposures. Apply a phase $\phi$ on S, invert the entire coherent preparation and test the original input, including field vacuum and reset collar. The acceptance probability is
$$
|A_R(n)+e^{i\phi}A_S(n)|^2/4.
$$
Use the original coherent coin or restore it before the inverse. Tracing out the field at the final test gives a different law. Subtract the $\pi$ result from the zero-phase result and the $3\pi/2$ result from the $\pi/2$ result. The two differences estimate the real and imaginary parts of $A_R A_S^*$. Their frequencies are $E_S-E_R$. The product weight of the two stationary lines exceeds 0.19207 at either gain. The R ground probability conditional on the cleared branch is 0.19902683 at unit gain. If starting with the even P line and selecting the indicated sharp ordering, the joint probability of that ordering, clearing and reaching the R ground line is 0.02487835.

## Separating the wrong peak

Draw two independent uniform integers in $0,\ldots,N-1$ with $N=65536$. Use the absolute difference as the delay. Take the real part after demodulating each complex estimate by $e^{-inhx}$. A line at $\delta$ contributes its nonnegative weight times
$$
F_N(h(\delta-x)) =
\left[\frac{\sin(Nh(\delta-x)/2)}{N\sin(h(\delta-x)/2)}\right]^2.
$$
The signed delay and its absolute value give the same cosine average. In the half-gain scan the largest peak in $[0,1]$ is near **0.05997**, a transition involving an excited reference. The [receipt](counter.json) retains that peak. The analysis uses the same samples and restricts the scan by the following independent energy inequalities. It is an exploratory reanalysis.

The stationary gap lies between 0.53 and 0.57. On $1/8\le x\le1$, any excited R line above 0.939 with S in its field vacuum is at least 0.04 away. Until $E_R=313/306-1+6\pi-0.04$, the same distance holds from its first alias. Bound every higher R line together by the second raw moment over that cutoff squared. On the prepared R word the moment is
$$
(71/153+J+\nu\cdot|\alpha|^2)^2+
\sum_j\nu_j^2|\alpha_j|^2+J^2/2<6.24 .
$$
The last term comes from two orthogonal flips. The probability of any S photon is below 0.036. These contributions plus $[N\sin(0.04h/2)]^{-2}$ give less than 0.06 for every unwanted contribution combined, including arbitrarily high aliases. The [bounds test](test_charge_transfer.py) checks the inequalities from the rational field records.

On the grid $x=2\pi k/(4Nh)$ the four observed bits give one real score in $[-\sqrt2,\sqrt2]$. With 65,536 independent sets of four, Hoeffding and a union bound over 13,908 frequencies and three scans give simultaneous 99% error $r=0.03119$ rounded up. For a selected maximum $m$ set $a=m-r-0.06$. If $a>1/N^2$, the true stationary gap must lie within $2\arcsin(1/(N\sqrt a))/h$ of that grid frequency, since the ground weight is at most one. A phase-erased control has zero expected contrast throughout.

The closest grid point retains at least $\operatorname{sinc}^2(\pi/8)$ of the stationary weight, with $\operatorname{sinc}(t)=\sin(t)/t$. Even at the simultaneous error limit, the ideal scan gives a radius below 0.000375 for either gain. The two intervals cannot overlap since their centers can each move by at most their own radius and the true gaps differ by more than 0.00288. This power bound uses the untruncated field under the specified ideal preparation and readout.

The [independent detector simulation](counter.py) reconstructs the waves from raw electric and face readings and uses direct matrix exponentials for the translations. It keeps six levels per R oscillator and the full coherent S return. It checks the energy inequalities on that finite R matrix. Its unit-gain interval is 0.55099–0.55160 and its half-gain interval is 0.55389–0.55446. Erasing phase yields no interval. The finite counts check the decoder. They supply no independent observation of the ideal Hamiltonian.

## Charging work and the individual reading

Average the two oppositely polarized static S fields to obtain $E_c$ and take half their difference $d$. Their scalar product vanishes. The common contribution is $\|E_c\|^2/36=13/36$, and $\|d\|^2/36=45/68$. The two-contact gap is the latter charging cost less the stationary R cost above that same background. The charge-even half gap at unit gain is 0.27563507.

For the [four preparations with a supplier](RESERVOIR.md), subtract the tree's electric cost in each arm. Its bridge flux is fixed by Gauss and it has no radiative mode. In a single-switch arm one contact has equal labels. The other has exactly the two-position Hamiltonian of the [dimer comparison](DIMER.md), with the potential recomputed using the signed bridge charge. The stationary readings use a fresh minimum-field preparation in each arm. The sharp driven deposits and the energy they radiate have their own records.

| Supplier attachment | Negative alone | Positive alone | Both | Both minus the two single costs |
|---|---:|---:|---:|---:|
| 6857 | 0.410742 | 0.443907 | 0.551270 | −0.303378 |
| 6859 | 0.572501 | 0.284347 | 0.551270 | −0.305577 |

All entries subtract the same stationary reference. Restoring the supplier for the joint switch makes the joint energy independent of its attachment. Neither single cost equals half the sum. A scalar on the weak doublet cancels at each site. A term proportional to signed charge can move energy between the two charged regions and their supplier without changing the total. These records support a held charge-transfer threshold. The assignment to a single electron above a physical vacuum requires an independent comparison.
