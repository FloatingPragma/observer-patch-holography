# Can an arrival at 13 distinguish two field clocks?

A free mode can make an additional full turn between successive records without changing any of its sampled readings. The two clocks predict different arrivals when observer 10 keeps the charged contact with 13 open during the field motion. The only terminal question is whether 13 receives the charge. The [calculated probabilities](weigh.json) include every field occupation.

| Records after launch | Principal frequency | One extra turn per record |
| ---: | ---: | ---: |
| 768 | at least 0.64010 | at most 0.003386 |
| 797 | at most 0.12795 | at least 0.88313 |

## What the two observers do

Use the [strict birth and charge calibration](IDENTITY.md) on Level 1 of `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Observer 10 holds the lower single, 11 the upper. Keep the colour thirds at 75, 76 and 77. Start 13 vacant, with the balanced longitudinal field and the c5 radiative vacuum. On a fresh replica for each duration, open just the 10–13 material contact with unit gain. Keep all 26 radiative modes active. Count the duration on 10's record sequence. At the booked stop both endpoints compare their local charge readings. The charge ends at 10 or 13. Intermediate passages are unread. The protocol reads only at the end and uses no spectral filter. The birth and enrollment are archived. The coherent durations and detection are supplied tests.

Use the [simultaneous release](release.py) for the entire duration $nh$, $h=1/3$. For oscillator $j$ the principal frequency is $\nu_j=\theta_j/h$, with $\theta_j$ the free turn in a record. Replace every $\nu_j$ by $\nu_j+2\pi/h$ in the control. Keep the mode basis, vacuum, electric kick, site potentials, record unit and charged contact fixed. For free propagation, integer occupation gives exactly the same sampled unitary in both cases. This equality also holds for a sequence of complete free steps alternating with instantaneous swaps. It need not hold for the exponential of the sum because the exchange displaces the oscillators. The simultaneous exposure and its comparison with observer records are assumptions of this apparatus.

## Why the bounds include the unresolved lines

Let $P_i$ be the projectors onto the two lowest simple lines, $\psi$ the initial charge at 10 and vacuum, and $X$ the terminal charge projector at 13. The [two-line calculation](spectrum.py) uses a displacement of opposite sign at each site to put the exchange in the same oscillator frame. At 10 the vacuum then has coherent amplitude $z/2$. For each computed line it keeps the residual inside the trial space and the complete outgoing creation amplitude from the highest occupation shell. Their squared norms add. The resulting residual bounds the distance from the reported energy to the spectrum. The exchange is nonnegative, so the third energy is at least the cheaper site potential plus the smallest oscillator frequency. The two residual intervals are disjoint below that floor. Each therefore contains precisely one simple eigenvalue. Dividing the residual by the minimum distance to the other interval or the floor bounds the sine of the eigenvector error angle.

Write $w_i=\langle\psi|P_i|\psi\rangle$ and $p_i$ for the charge probability at 13 on line $i$. The sine error bounds each probability error. Use $w_i^\pm,p_i^\pm$ for the upper and lower bounds, with lower bounds clipped at zero. Put

$$
 r=1-\sum_i w_i^-,\qquad S=\sum_i w_i^- p_i^-,\qquad
 m=\min_i\sqrt{w_i^+p_i^+}.
$$

The omitted part has norm at most $\sqrt r$ at any duration. Its projected norm obeys the same bound. The two vectors $v_i=XP_i\psi$ satisfy $\|v_i\|^2=w_ip_i$. Since $X\psi=0$, their sum has norm at most $\sqrt r$ at launch. Their difference consequently has squared norm at least $2S-r$ by the parallelogram identity.

At the chosen duration let $\delta_0,\delta_\pi$ bound the distance of the relative phase to an even or odd multiple of $\pi$, respectively. The replay adds $nh$ times both residuals to each nominal angular distance. Removing a common phase lets the smaller vector carry all the phase error, with norm change at most $m\delta$. Thus, for the arrival probability $p$,

$$
 \left(\sqrt{\max(0,2S-r)}-\sqrt r-m\delta_\pi\right)_+^2
 \ \le p\le\
 \min(1,2\sqrt r+m\delta_0)^2 .
$$

At 768 records the principal phase is within 0.01270 radians of $79\pi$, the extra-turn phase within 0.06100 of $80\pi$. The omitted weights are below 0.02702 and 0.000192 respectively. These are numerical enclosures using the reported eigensolver residuals and analytic occupation tails.

## A finite count comparison

The durations are exploratory choices. The calculation examined 256, 512, 768 and 777 records and scanned the integers from 1 through 999. The 797-record comparison reverses the order of the predicted arrivals. On 64 independent heralded launches per duration, a two-sided Hoeffding bound with a union bound over the two durations gives a simultaneous 99% radius $\sqrt{\log(400)/128}<0.217$. The two predictions expanded by that radius are disjoint at both durations. An observed arrival fraction outside a branch's expanded range at either duration rejects that branch at this joint level. Both branches can fail. The bound assumes correct preparation, the specified clock and ideal terminal detection. A missing reading requires an explicit loss model. No terminal count sample enters the prediction.

The [independent calculation on a one-mode example](test_identity.py) exponentiates the electric translation directly in the launch frame and checks both terminal probabilities against the bounds. A distinction on this apparatus would test the two simultaneous generators. It would leave other logarithms of the free step and the identification of the charged single as an electron to separate comparisons.
