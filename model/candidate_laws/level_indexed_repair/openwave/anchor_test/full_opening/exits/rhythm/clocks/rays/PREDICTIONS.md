# A fringe at 32 and a fourth release

**2a and 2b · OW-03, OW-26 and OW-27.** Observer 32 can distinguish two supplies from [reports already delivered](README.md) even when every local signed total agrees. If the matched periods have a common stationary interpretation, three observers together can rule out a class of clocks. On a second, explicitly restricted class they can predict the result of a two-level interference test and a relation between four free releases. **The records establish the inputs H, P, Q and K. The physical tests below are prospective.**

[Exact checks](transfer.py) · [Long comparisons](long.py) · [A different preparation](OLD_FLOW.md) · [Shorter intervals](../switched/ONE_BIT.md) · [Two pulse trains predict a release with no fall calibration](OPTICS.md)

## What the stationary interpretation adds

Keep a single preparation, priority and traversal throughout a comparison. Use the same three supported observers 1, 32 and 33 at fixed areal radii in a static spherical vacuum band. In light-speed units assume

$$
F_i(s)^2=1-m_s/r_i-\lambda r_i^2>0,\qquad
\tau_i(s)=F_i(s)D_s,\qquad m_s=2M_s .
$$

The mass parameter may change between supplies, with the same $\lambda$. Each observer times its own interval between successive markers. Assume that they span a **common stationary interval** $D_s>0$ at a given supply, allowing a different starting phase at each station and arbitrary changes of span across supplies. This is an extra comparison of rates. Matching the relays and repeating every signed word do not prove it.

The matrix with one row per supply and one column of squared durations per observer has rank at most two. Every column is a linear combination of $D_s^2$ and $m_sD_s^2$. Unknown fixed station gains and an arbitrary common rescaling on each trial preserve the rank.

## A test even for nonlinear pricing of whole blocks

Use the long blank. At each station suppose that equal vectors of signed contact totals imply equal duration across settings, for the measured whole blocks and their concatenations. Require positive durations and additive repetition. No cost is assigned to an individual posting or gap.

* At 1 five zero blocks have the same totals as 357 blocks at 2/5. Five blocks at 3/16 match 336 blocks at 2/5. In fact the complete signed words match on these comparisons.
* At 32 one block at zero or 3/16 matches 63 blocks at 2/5 by totals. At 33 the corresponding matches take 65 and 64 blocks. At these stations the test uses totals and allows the order to differ.

These comparisons fit inside the [long acquisitions](long.json). Thus durations must be proportional to H at 1, P at 32 and Q at 33, each with its own fixed positive gain. Removing the gains, the squared matrix has determinant

$$
\det\begin{pmatrix}
357^2&63^2&65^2\\
336^2&63^2&64^2\\
5^2&1&1
\end{pmatrix}=-84672.
$$

Consequently at least one premise fails. Order, delivered information, changing radii or unequal stationary spans could all matter. The test cannot decide between them.

## What four strengths force for power laws

Let $s=K/H$ be read locally from the two reports. Try durations

$$
\tau_1=c_1 H,\quad \tau_{32}=c_{32}H(P/H)^p,\quad
\tau_{33}=c_{33}H(Q/H)^q .
$$

Allow an additional common multiplier per setting. The station gains and the two independent powers are positive and fixed. The rule adds on repetitions at a fixed rate. We assume nothing here about combining different rates. The [balance and measurements](README.md) give $17P/(3H)=1+s/3$ and $357Q/(65H)=1+16s/65$. By rank, the three functions

$$
1,\qquad (1+s/3)^{2p},\qquad(1+16s/65)^{2q}
$$

have a nontrivial linear relation on the four distinct supplies. Both nonconstant coefficients must be nonzero by strict monotonicity. Rolle's theorem implies that the ratio of the two positive derivatives takes one value at least three times. Its logarithmic derivative therefore vanishes at least twice. It is

$$
\frac{2p-1}{3+s}-\frac{2q-1}{65/16+s}.
$$

The numerator over a common denominator is affine. Its two coefficients must vanish. The offsets differ, so **both powers equal one half**.

For a consistency check put $\rho_1=0,\rho_{32}=1/3,\rho_{33}=16/65$. Choose any $\chi>1/3$ and length $\ell>0$. Take

$$
r_i=\ell/(\chi-\rho_i),\quad \lambda=0,\quad m_s=\ell s/(1+\chi s),
\quad F_i(s)^2=\frac{1+\rho_i s}{1+\chi s}.
$$

With $D_s$ proportional to $H\sqrt{1+\chi s}$ this realizes the required duration ratios with suitable fixed gains. The choices $\chi=1,2$ fit the same ratios and give different release sizes. These examples check the rate equations only. Replacing s by $s^2$ throughout this construction gives a different local clock using the very same reports outside the power family. The four books cannot establish a unique clock.

## One local quantum test and one bearing

Form the dimensionless comparison

$$
R_i(s)=\frac{\tau_i(s)/\tau_1(s)}{\tau_i(0)/\tau_1(0)}.
$$

The power result requires $R_i^2=1+\rho_i s$. At 3/16 this gives $\sqrt{17/16}$ at 32 and $\sqrt{68/65}$ at 33 for R. The whole-total rule instead gives $17/16$ at 32.

On independent matched copies use [two averages of a transition scan](../../../../../../../openRSI/thermal/shells/TURN_SCAN.md) to calibrate the number of turns at 32 on zero supply and the ratio of durations at 1 between zero and 3/16. Require stable tunable transition frequencies, enough tuning range, repeatable exposures, calibrated preparation and readout, and no back reaction on the records. At 32 set 16 turns at zero. Multiply that drive strength for 3/16 by $\tau_1(0)/\tau_1(3/16)$ from the reference scans. Fix the choice before inspecting the 3/16 response at 32.

This gives $16R_{32}$ turns. Under the power result that is **$4\sqrt{17}$ turns**, between 16.492 and 16.493. The whole-total alternative gives **17 turns**. Prepare a balanced superposition at the first marker and test return against a stored phase at the second. The ideal return probability at x turns is $\cos^2(\pi x)$. For total phase uncertainty at most 1/50 turn, the first prediction is below $1/125$, the second above $249/250$, by $\sin^2 y\le y^2$ and $\pi<22/7$. Bound additional visibility, readout and sampling errors separately. The transition and probability law are supplied here. A native phase reference and its response on these records remain open.

For a second check send an oblique free ray from 1 to i in each setting. Measure both angles from the local radial lines. Conservation of angular momentum per energy gives $r\sin\theta/F$ constant along the ray. Thus the ratio of absolute sines at arrival and launch, divided by that ratio on zero supply, must equal **the same R**. This uses the [stationary optical assumptions](../../../../../../../openRSI/thermal/shells/BEARINGS.md). A paid relay alone supplies no such observation.

## Hold out one gravitational response

Work in the same band with the power result, or start from independently established $R_i^2=1+\rho_i s$. Set $f_i=r_i-\lambda r_i^3$. Dividing the squared lapse ratio by its zero-supply value and subtracting one gives

$$
\rho_i s=\frac{f_i-f_1}{f_i-m_0}\frac{m_s-m_0}{f_1-m_s}.
$$

Both nonzero slopes require $f_i\ne f_1$. Hence one constant $\chi\ne0$ works at every nonzero supply and for both receivers,

$$
\frac{m_s-m_0}{f_1-m_s}=\chi s,\qquad
m_s-m_0=(f_1-m_0)\frac{\chi s}{1+\chi s}.
$$

The denominator is positive since $f_1-m_s>0$. If the mass parameter increases then $\chi>1/3$ since $(f_i-f_1)/(f_i-m_0)<1$. If it decreases then $-5/2<\chi<0$ by the largest supply.

At one fixed station release a probe from rest. Measure the initial fractional inward change of areal radius per squared unit of probe proper time. The [free radial release](../../../../../../../openRSI/thermal/shells/RELEASE.md) gives

$$
J(s)=-\ddot r/r=M_s/r^3-\lambda,\qquad \Delta(s)=J(s)-J(0).
$$

Keep the same radius, procedure and units. Write $A=\Delta(3/16)$, $B=\Delta(2/5)$ and **withhold** $C=\Delta(1/6)$. The three changes have the same nonzero sign. Since $1/\Delta$ is affine in $1/s$,

$$
\frac{17}{C}=\frac{21}{A}-\frac{4}{B},\qquad
\boxed{C=\frac{17AB}{21B-4A}} .
$$

Moreover $A/B=(15/32)(1+2\chi/5)/(1+3\chi/16)$, increasing in $\chi$. For $B>0$ the ratio must exceed **one half**. For $B<0$ it must lie below **15/32**. A response simply proportional to supplied rate fails either comparison. With finite resolution propagate the joint uncertainty of the three calibration readings, including their shared baseline. The prediction requires the denominator to stay away from zero.

This is a prediction across settings without a fitted mass profile. It still needs independent identification of the stationary band, common spans, physical clocks, probe and areal ruler. The extra admissions are a measured intervention. No energy conversion, universal strength of gravity, unconstrained field theory or free dynamics follows from this rank test.
