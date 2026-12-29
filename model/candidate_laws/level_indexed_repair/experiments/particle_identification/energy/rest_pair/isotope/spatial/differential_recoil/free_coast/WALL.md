# Independent support bound during the two free coasts

The interior launch aperture reads zero outside the 63 enrolled bins, at gain $2^{44}$. The squared norm outside is at most half a count plus a numerical allowance of $10^{-14}$. The nearest wall is 2,016 hops from this aperture. Remove the constant diagonal phase. The hopping operator has norm at most 256 and moves support by at most one bin per factor. The intervening grating is diagonal and unitary. Thus the total amplitude that initially occupied the aperture can deliver to the two wall bins at any time through dwell two is at most
$$
\sum_{j\ge2016}512^j/j!\le (512^{2016}/2016!)/(1-512/2017)<10^{-100}.
$$
The product of the two exponential expansions obeys the same bound by the binomial formula. Adding the initial outside norm gives wall amplitude below $2\times10^{-7}$ at every time.

Zero-pad the packet into the ring of the 8,192 Fourier channels. Its signed momentum operator $P$ has norm at most $\pi/h$, with $h=1/16$. Uniform hopping on this ring conserves $P$. Cutting the two exterior bonds gives the actual hard-wall box and an empty complementary chain. Acting on a packet within the box, the difference $V$ between the two generators has norm $\|V\psi\|=128\sqrt{p_{\rm left}+p_{\rm right}}$. Hence $|d\langle P\rangle/dt|\le2\|P\|\|V\psi\|$ during either free coast. Integration through both dwells bounds the total variation due to the walls by 0.0052. The independently measured momentum differences on the two coasts bound their net changes more tightly.

For comparison with instantaneous velocities, the same tridiagonal matrix gives $d^2\langle x\rangle/dt^2=(256^2 h/2)(p_{\rm left}-p_{\rm right})$. Thus the acceleration magnitude on either interior coast is below $10^{-10}$. The reported velocities are the two measured unit-dwell displacements.

The position and directional momentum meters use gain $2^{18}$ with half-count rounding plus a $2\times10^{-8}$ numerical allowance. The upper-branch population meter uses gain $2^{35}$ with an additional $10^{-11}$ allowance. Hard-wall sine propagation was cross-checked against a separate sparse matrix exponential for every half dwell. The standard-library reader verifies the phase standard, branch correction, paid clocks and interval arithmetic. [Calculation](read.py)
