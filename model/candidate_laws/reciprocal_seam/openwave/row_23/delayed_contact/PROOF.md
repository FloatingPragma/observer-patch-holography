# What frequency does the freely waiting pair contribute?

The [fixed-time drive](README.md) selects the frequency in the source preparations. This earlier, independent comparison resolves how long the charge remembers a pulse by varying the delay before the last contact. It determines a retarded response. The [three-source cross-check](TRANSFER.md) follows the same delayed response to a second charged receiver. The two experiments use different preparations and observers.

[Design](DESIGN.md) · [Direct coherent propagation](acquire.py) · [Records](records.json) · [Receiver calculation](read.py) · [Independent optical calibration](../pair_response/modes.json)

## The isolated charge transition

Use the same [full Level 1 sphere and clocks](README.md#source-contacts-and-receiver) and the registered c1–c6 construction. Angles are measured in radians per local record. On separate copies the two endpoints compare the strict pair in two quadratures. Write the ket overlap $v_n=(2p_n-1)-i(2q_n-1)$, conjugate to the contrast convention in the earlier [pair study](../pair_response/README.md). The first positive phase is $\Theta=-\arg v_1$. For an optical line j the measured signed seam profile has component $r_{ij}$ at pair i. Three free amplitudes give $\cos\phi_j=(y_0+y_2)/(2y_1)$. Put

$$g_j=\frac{\Theta r_{ij}^2}{\sin\phi_j},\qquad
G=\sum_j g_j,\qquad \lambda=\Theta\left(1-\sum_j r_{ij}^2\right).$$

The shift of a transferred charge has a static part and a transverse part. Orthogonality of the unit transverse profiles gives the static fraction of the squared shift in parentheses. The common action conversion is measured at the isolated first step. Thus the line frequency $\lambda=h\|d_i^G\|^2/(2\kappa)$ is fixed before the delayed contact. The [Weyl lift of the step](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/pair_field/NOTES.md#25-phase-reader) gives

$$v_n=\exp\left[-in\lambda+\sum_j g_j(R_j^n-1)\right],\qquad R_j=e^{-i\phi_j}.$$

In fact $g_j=|\alpha_{ij}|^2$ is the squared displacement on line j. Undoing the birth after n steps leaves $(R_j^n-1)\alpha_{ij}$, and the overlap with the original Gaussian gives the formula. This predicts the [separately acquired isolated readings](controls.json) through 257 records to better than $10^{-7}$. The three rates in address order are **0.06952006, 0.06153672 and 0.06029014**. All transverse frequencies exceed 0.366. The rates measure relative action of an electric transfer between the two words. No rest mass or unique lightest charged particle outside the census has been assumed.

## How the dose enters

Herald the unshifted outcomes of all three strict writes. Include the lowest two calibrated incoming waves, one at a time, with both signs of unit amplitude. Run J on one target M at time zero. After L = 1 or 2 free records apply the inverse. Wait another t records, 0 to 255, then use a contact with phase $\gamma$ to read the moved word. At all other sites the charge words are fixed. The first and second incident phases X and Y are the signed local electric comparisons summed separately over their respective records and multiplied by $2\Theta/3$. The [incident-wave identity](../pair_response/INCIDENT.md#exact-small-signal-prediction) commutes out the common coherent displacement. The two intervals contribute the phases $\delta=\pm X$ and $\pm Y$ only on the moved word. The four settings $0,\pi,\pi/2,-\pi/2$ reconstruct the reading at the cancellation point $\gamma=\mp Y$ offline. For values $a,b,c,d$ of any such two-word comparison this interpolation at $-y$ is

$$\mathcal I_y=\tfrac12[a+b+(a-b)\cos y-(c-d)\sin y].$$

It follows from the constant and two first harmonics of the relative phase. Uniformly averaging the settings instead erases the coherence in the charge basis and removes the delayed effect.

## Exact delayed response

Use basis blank, unshifted, moved, absorbing the sign of the moved ket. Write $|h\rangle=J^\dagger|1\rangle$ for the pulled-back moved word, and $s=\langle h|0\rangle=-1/2$. Here 0 and 1 are the two nonblank words. The squared components of h are $1/2,1/4,1/4$. In the dressed basis let U be the free step with zero shift and V the free step with the shift. Remove the vacuum phase so that $U|\Omega\rangle=|\Omega\rangle$ and $\langle\Omega|V^n|\Omega\rangle=v_n$. After the first two contacts the joint vector is

$$|0\rangle|\Omega\rangle+s|h\rangle(e^{-i\delta}V^L-I)|\Omega\rangle.$$

After the free wait, projection onto h with the late turn canceled leaves the field amplitude

$$s[I+D(e^{-i\delta}V^L-I)]|\Omega\rangle,\qquad D=(3U^t+V^t)/4.$$

The derivative K of its squared norm at zero incident phase equals the difference between opposite phase readings divided by $2\sin X$ exactly, since the constant and cosine cancel. All sine magnitudes exceed 0.0025. Expanding $2|s|^2\operatorname{Im}\langle\Omega|(I-D^\dagger)DV^L|\Omega\rangle$ gives

$$K(t)=\frac1{32}\operatorname{Im}\left[2v_L+v_{L+t}-3\frac{v_L^2|v_t|^2}{v_{L+t}}\right].$$

The last quotient is $\langle\Omega|V^{-t}U^t V^L|\Omega\rangle$. Its two coherent displacements are $(R^t-1)\alpha$ and $R^t(R^L-1)\alpha$. Their overlap is $\bar v_t v_L$ times the exponential of their complex inner product $\sum g_j(1-R_j^t)(R_j^L-1)$, giving the quotient above. The division is regular since $|v_n|\ge e^{-2G}$.

Before the last contact the moved probability is $[1-\operatorname{Re}(v_L e^{-i\delta})]/8$. This is constant throughout the free delay. With a private copy of the intermediate word the post-contact probability is $1/4$ minus half that pre-contact probability. Hence both controls lack a delayed line. In contrast the unmarked K changes sign. All 3,072 direct response comparisons agree with the independently calibrated formula within $2.48\times10^{-10}$. Omitting the late phase correction changes a slope by as much as 0.04352. The two incoming frequencies give corrected slopes agreeing within $2.41\times10^{-10}$.

The mean at a different seam changes after one more free step by the calibrated sharp pulse there times the change in moved probability at the last contact. Direct quadrature calculations at delays 0, 17, 53 and 160 agree within $1.01\times10^{-12}$. The separate [two-charge calculation](TRANSFER.md) uses a longer propagation time and the receiver's own charge as well.

The matched contact has a useful freedom. Replacing its action on the word orthogonal to the strict image by a constant phase multiplies s by that phase and the corresponding word component of h by its inverse. This preserves $|s|$ and every squared component of h, so the probability and the traced response are unchanged when the return is the adjoint. [Five phase checks](controls.py) test the complete two-interval amplitude products. This statement concerns constant phases on that one unused direction in the private-coin sector. An operation that stores a word or changes the phase as a function of time is different.

## A line for every continuation

Write $u=v_L$, $r_j=|1-R_j^L|$ and $H=\sum g_j r_j$. Remove just the bounded optical modulations in the two delayed terms of K. This leaves the constant plus sinusoid

$$K_*(t)=\frac1{32}\operatorname{Im}\left[2u+e^{-G}
(e^{-i\lambda(t+L)}-3u^2e^{i\lambda(t+L)})\right].$$

The magnitudes of its two Fourier coefficients are $A=e^{-G}|1+3u^2|/64$. The omitted exponent in the first term has magnitude at most G. In the quotient it is bounded by $G+H$. Using $|e^z-1|\le e^{|z|}-1$ gives a **uniform** remainder

$$B=\frac{e^{-G}}{32}\,[e^G-1+3|u|^2(e^{G+H}-1)].$$

Over all three pairs and both initial lengths, $B<0.0085$ and $A-B>0.048$. The same bound holds for the signed emission after subtracting the pre-contact constant. At any fixed nonzero analysis frequency, averaging the Fourier coefficient of the remainder over any number of records costs at most B. The normalized geometric sum of a different exponential tends to zero when the frequency difference is nonzero modulo $2\pi$. Thus in arbitrarily long finite continuations the lower limit at the principal rate exceeds 0.048 and the upper limit away from both signs of the principal rate is below 0.0085. Subtracting the sample mean has no effect on this limit. This allows smaller folded optical lines. The comparison is a statement about the family of continuing record programs, with no infinite clock assumed. The [charged receiver bound](TRANSFER.md#bound-for-the-charge-receiver) keeps its additional optical correlations.

[Reproduction and resolution](README.md#reproduction)
