# From an independently measured source to a wait at 8

**2a and 2b · OW-27 calibration · bounded Level 202, opening 1486.** Reserve the [two settings with the reversed round trip](EXPANDED.md). In the pooled [current cuts](CURRENT_WORDS.md) the path counts change from $(1,2)$ to $(0,0)$. At 40 the report changes from 38 to 39. This identifies the records to compare. A count in that window has no established normalization as a stress or as a duration.

Here is a conditional prediction for a separate instrument at 8. It distinguishes two flight models even when the relative bearing of 8 and 19 is unknown. All symbols below denote readings or reconstructions on these same trials.

## What to withhold

Use an early range L measured by round-trip radar between supported 8 and 19 with known turnaround, in units with light speed one. Use the [supported plane](MOTION.md) over the relevant signal paths. Fix a common proper-time unit and align the clocks to a common phase in the early flat region. Write $u=U(t)$ with $U'(t)=\exp q(t)$, $q=0$ early and q nondecreasing. Directed increments of u between these two stations are $\delta,2L-\delta$ with $0\le\delta\le2L$. The reconstruction has the same aligned maps for X and Y in both trials. This is a comparison hypothesis to check if the source changes. Matching early contacts alone cannot certify a later nonlinear map.

At 8 in B time issue of Y at y. At 19 measure H from **first light** of Y to issue of R, including any hold at 19. At 8 retain the hold $w_R$ of R separately. Withhold the date of first arrival of R from the fit. Also withhold the difference D of the two holds on X. Use the two short local gaps $g_A,g_B$ defined in [the pair test](EXPANDED.md). The instruments for first light must be passive. A mark used to change the assigned dates or the schedule would require a new test.

## Direction-independent bounds

Let $F_\ell(t)=U^{-1}(U(t)+\ell)$ and $j(t)=F_{2L}(t)-t$. The round trip J measured at 8 obeys
$$
 V=J-w_R=F_{2L-\delta}(F_\delta(y)+H)-y,\qquad
 \boxed{ j(y+H)\le V-H\le j(y) .}
$$
In fact for $a=F_\delta(y)$ the final value of u is $U(y)+2L+U(a+H)-U(a)$. The last difference increases weakly with a, since $U'$ is nondecreasing. Evaluate at $\delta=0,2L$. Both endpoints are possible on this single path when axial placements are allowed. Other measured links could narrow the interval.

Under the matched-prefix hypothesis for X and Y, predict at 8
$$
 g_A+g_B+w_R+H+j(y+H)\ \le D\le\
 g_A+g_B+w_R+H+j(y).
$$
Compare the round trip first. It tests the flight model without the cross-trial timing hypothesis. Then compare D. A failure of the second equality $D=g_A+J+g_B$ with a successful round trip would direct attention to the cross-trial match. The two comparisons share entries. Treat their errors jointly.

**Control.** With flat propagation and fixed supports, $V-H=2L$. If $q>0$ on a positive-length part of the flight defining $j(y)$, the upper bound is strictly smaller. More generally a certified lower bound $q\ge q_*>0$ from y onward gives $V-H\le 2L\exp(-q_*)$. This separates the two predictions only to the extent that range, first-light and handling errors permit. A change of the supports or of the early range is a competing explanation unless independently excluded.

## Which source reading would suffice?

On the [calibrated contraction branch](RADAR.md#the-independent-source-prediction) with zero initial q and slope, $2q''=G_{19}$ in proper time. For $t_0$ in the early flat region one sufficient reading is a lower bound on
$$
 q(y)=\tfrac12\int_{t_0}^y (y-t)G_{19}(t)\,dt .
$$
In a finite set of bins let $m_i$ be the independently measured excess stress in the supported direction at 19, $\epsilon_i$ its error and $\rho_i$ a bound on $|G_{19}-\kappa T|$ from the entropy and area comparison. If the bounds apply throughout each bin, put $c_i=\int_{\text{bin }i}(y-t)\,dt$. Then
$$
 q_*=\tfrac12\sum_i c_i\,[\kappa(m_i-\epsilon_i)-\rho_i]
$$
is valid for positive calibrated coupling. For samples alone subtract a certified weighted quadrature error as well. Positive $q_*$ gives a strict shortening of at least $2L(1-e^{-q_*})$ against the flat return, without fitting a bearing to R.

This closes the finite implication **conditional on those inputs**. The signed books establish the identities and order of payments. They contain no independent area and stress calibration, proper phase, first-light response or supported radar range for this pair. In particular the zero path counts in B do not imply zero earlier integrated stress. The received reports are established on the executable law. The shortening awaits the source and apparatus premises.
