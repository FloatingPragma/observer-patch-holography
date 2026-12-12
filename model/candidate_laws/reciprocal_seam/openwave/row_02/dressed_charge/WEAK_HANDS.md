# Can the same negative single spend longer on one material clock?

**Both end observers read $7\pi$ at reunion. The lower has accumulated $2\pi$ more booked exposure on the early delivery.** Two fillings of the same ring separate an active load phase from a charge phase. The registered exchanges give both rates consistent with zero. Moving the extra booking from receiver to donor detects a phase error at the receiving contact. A matching error on all transfers gives exactly the same probabilities as an action accumulated during the bookings.

[Exchange and clock banks](weak_hands.py) · [Independent signed records and controls](test_weak_hands.py) · [Stationary delivery](../enclosure/transport/transfer/README.md) · [Matched-count theorem](../enclosure/residence/README.md) · [Current and exchange durations](WEAK_DURATION.md)

## Two clocks meet again

Use the twelve contacts of the [enrolled ring](../enclosure/transport/readings.json), release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. The replay binds that receipt and the [transfer receipt](../enclosure/transport/transfer/readings.json) by SHA-256. The archive supplies the contacts. The following are calculated probabilities and simulated counts on replicas. They require a coherent choice of delivery time, full exchanges on the booked seams, a continuing record programme and separate port-zero hands timed on both ends. These bookings bypass terminal competition. No granted terminal appointment is inferred.

Use ring observers A 1553777120, M 1553777123, R 1553777122, 1553777041, 1553777043, 1553777040 in order. A starts with L. Fill the five other seats with vacancies V or neutral uppers U. Three positive colours occupy the leaves of seats 0, 2 and 4. Every other leaf has an upper. Use the stationary electric preparation 024 with c5 fluctuations. A and R make extra round trips with their own positive neighbours 1553776928 and 1553777134.

After one common free record, apply T early or late. T moves L three forward, waits one free record, moves it four back, waits one record and moves it three forward. The two orders are T then middle, or middle then T. In the middle, make $r$ receiver round trips, $a$ donor round trips, then wait $n$ free records. A round trip applies the full exchange twice. After both orders finish, bring the number of round trips at each station to $\max(r,a)$ with common extra pairs. Read the control only after the common return. Keep both exits. Erase every other mark of the order, including any held by the work supply. Calibrate paths and clocks on other copies.

Each free record advances the field under [c3 and c6](../../../SPEC.md#declared-construction). Park field propagation during the bookings. Advance each participating end's [material hand](../../../coupled/coupled_run.cpp#L226-L245) by six increments of $\pi/6$ per full exchange. This uses the terminal calibration of twelve increments per round trip, split evenly here. Park that hand otherwise. T advances A and R by $5\pi$ each and M by $6\pi$. The two reunited arms have identical readings at **every** owner. A and R also match one another. Each has $3+n$ free records including the opening.

| Middle $(r,a,n)$ | End hands at A and R | Early minus late exposure of L | Vacancy Y fraction with trial rates | Upper Y fraction with trial rates |
|---|---:|---:|---:|---:|
| (0,0,1) | $5\pi$ | 0 | .500000 | .500000 |
| (1,0,1) | $7\pi$ | $2\pi$ | .750000 | .370590 |
| (0,2,9) | $9\pi$ | $-4\pi$ | .066987 | .750000 |
| (1,1,1) | $7\pi$ | 0 | .500000 | .500000 |
| (21,0,1) | $47\pi$ | $42\pi$ | 0 | .853553 |

On fresh copies read the load and electric charge at both ends of each exchange. The table of currents gives the free count, edge, two loads, two charges and two opposite changes in electric thirds. Edges 0 to 5 go forward on the ring and 6 to 11 point from each ring seat to its leaf. During the receiver test R reports +4 then −4 on early delivery and +1 then −1 on late delivery. Replacing vacancy by upper leaves every electrical reading unchanged. Retaining a copy of the middle charge erases the contrast.

The spoke reads −1 before the pair, then +3 or 0, then −1. The temporary changes in squared electric work are $2/9$ and $-1/36$. The controller must return these payments coherently. At any one record the translations commute, so each spoke pair cancels before the next field advance. The ordered phase calculation gives zero and unit visibility. Both orders start and finish at $7/36$ and reach $11/18$ at peak. This equality of net work does not calibrate phases left by the controller.

## Two rates and a held transfer

Write $\mu N+bq$ for a trial action rate in radians per active exposure. N counts the two participating loads, q their total charge in thirds. The colour contributes equally in both orders. At a control phase $\theta$ of early relative to late, the two positive fractions are $X=(1+\cos\theta)/2$ and $Y=(1-\sin\theta)/2$. Subtract each filling's idle angle. For the receiver test divide by the measured extra duration to get slopes $s_V,s_U$. With fixed transfer phases,

$$
 s_V=-\mu+3b,\qquad s_U=3b,\qquad
 \widehat\mu=s_U-s_V,\qquad \widehat b=s_U/3 .
$$

Select the branch $|s_V|,|s_U|\le 1/8$. Extra integer cycles alone cannot separate aliases outside the chosen branch. The native exchange estimates are **−0.00000210 to 0.00000239** and **−0.000000355 to 0.000000393**. Inserting $(\mu,b)=(1/8,1/72)$ gives **0.1249971 to 0.1250031** and **0.01388852 to 0.01388943**. The table reports Y fractions for this control.

Use only the receiver slopes to predict the three remaining intervals by multiplying by the signed difference of the two measured durations and reducing modulo $2\pi$. On the donor vacancy test the prediction is 1.04717 to 1.04722 and the measured interval is 1.04719 to 1.04721. All six held intervals overlap their predictions for the registered exchanges and for the active rates.

An error confined to M–R can reproduce **both** receiver slopes. At a swap $i,j$ let it add phase
$$
 -(\tau_i-\tau_j)(\eta\,\Delta N_i+\beta\,\Delta q_i)
$$
using the local material readings at the transfer and the changes at i. Set $(\eta,\beta)=(-1/8,-1/72)$ and zero active rates. On the donor test the vacancy angle lies within 0.000008 of zero. On the balanced test it is near $-\pi/6$. Both fail the common-rate predictions. The upper tests fail too. Repeating the inverse on the donor with **negative** duration gives an independent estimate. Receiver minus donor recovers **0.1249959 to 0.1250041** and **0.01388823 to 0.01388952** for the differences of the two contact errors, donor minus receiver. The two slopes together predict both balanced readings. The arrival sweep alone misses this distinction.

## What unequal readings can identify

For load or charge $z$ let $H_z=\sum z_i\,\Delta\tau_i$ use the stock held during each increment. At the end of each exchange apply its changes at the two end readings. The two hands gained equal increments, so using the initial or final difference gives the same answer. Directly expanding the boundary gives

$$
 \left[\sum_i \tau_i z_i\right]_{\rm start}^{\rm end}
 = H_z+\sum_{i,j\ {\rm transfers}}(\tau_i-\tau_j)\Delta z_i .
$$

Both boundaries coincide between arms. Thus the difference in the second term is **minus** the exposure difference, even when the intermediate clocks disagree. Matching all transfer readings would force that difference to vanish. The free record counts match as required by the [residence theorem](../enclosure/residence/Residence.lean). The material readings at transfers need not match.

At fixed readings the error is conjugation by the diagonal phases $\exp[-i\tau_i(\eta N_i+\beta q_i)]$ at the two ends. It preserves probabilities of every sharp exchange, its inverse at the same clock difference and all transfer amplitudes at matching readings. For charge the phase per unit transported around a closed path at fixed readings sums to zero. The test checks the conjugation on every signed repair and exchange column. Applying the same error at **all** transfers leaves only $(\mu-\eta,b-\beta)$ in each interference probability, including the held comparisons. The two inversions determine these combinations locally and their difference. An independent phase calibration at unequal readings is needed to separate them. This ambiguity uses transfer phases alone, even if the [occupied-duration apparatus fee](WEAK_DURATION.md) is excluded.

## Can two physical hands supply the error alone?

The 21-cycle test separates an elapsed count stored in a controller from two two-mode hands. Suppose that in the absence of an active phase the inserted pairs do nothing beyond the hand rotations, with all other systems restored coherently. Give the following delivery any fixed operation on the complete input, including both hands. Give it no cycle count or other record of that setting. The final balancing pairs are common operations on the material and hands, leaving the control alone.

The receiver and leaf hands each turn by $42\pi(5-\sqrt5)/2$, near 29 full turns. Let $\delta_i$ be each small remainder measured on matched copies. The extra product rotation has its eigenphases in an arc of width at most $w=|\delta_R|+|\delta_{\rm leaf}|$. For any pure input, including all references, its overlap with the rotated input is a convex combination of these eigenvalues with modulus at least $\cos(w/2)$ for $w<\pi$. Purification and contraction of trace distance bound the change of **any** exit fraction by $\sin(w/2)$. The extreme superposition attains the input bound.

The hand clicks give an upper bound **0.1334**. The trial rates change Y by more than **0.49999** with vacancies and **0.35354** with uppers. The imitating transfer therefore needs information or action beyond these two hands. A reversible programme retaining winding counts can provide it. The registered exchange gives no such phase. The bound also leaves an occupied-duration fee or residual work record untested. These bookings establish no unequal **passive proper times**, relation to rest action or absolute electron price.

## Resolution

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_hands`. Seed 1553777122 uses $2^{42}$ simulated copies per scalar bank. Port-zero cosine and sine probabilities are $1/6+(\cos\alpha,\sin\alpha)/(4\sqrt3)$ on separate copies, with $\alpha=(5-\sqrt5)\tau/2$. Subtract the local idle angle, resolve one positive increment in the first half turn and select the winding nearest its calibrated multiple. Check the winding separation including both errors. Intersect the receiver and leaf intervals on both paths under the common exposure assumption. One receiver round trip gives 6.28315 to 6.28323, both final stations give 21.99113 to 21.99117.

For each probability take $\epsilon=\sqrt{\log(8192/.01)/(2\cdot 2^{42})}+10^{-10}$. The complex radii for the hands and exits are $4\sqrt6\epsilon$ and $2\sqrt2\epsilon$. Use the arcsine of radius over observed modulus for angle error. Sum errors in differences and use interval extrema for products and division. The simultaneous counting coverage exceeds 99% by Hoeffding and the union bound over fewer than 4,096 settings. It assumes the supplied clocks, timing ratios, programme and preparations.
