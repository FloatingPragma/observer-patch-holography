# Weighing a recoil from the neutral member alone

**The neutral reversal gives a charged band edge of 0.041289 to 0.042028 in neutral energy units** when both stocks use unit exchange. Allowing an unknown charged gain gives 0.03857 to 0.04530 from the first two settings. Two larger kicks then discriminate the sine dispersion from a model with momentum proportional to pitch phase.

These are predictions for an ideal scattering experiment. Take the [vacancy guide](NATIVE_ARM.md) starting at 2661 and 2663 on `20261203-electric-seams-v1/level4`, seed 2026120113. Run manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, journal SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. Return one neutral upper from custody onto the mobile vacancies. It changes no electric reading. Take the alternating cuts, matching clocks and energy scale of the [one-stock experiment](RECOIL_CLOCK.md). Extend the interior periodically in both directions. The infinite leads, incident waves and asymptotic velocity detectors are supplied here. No finite flight on 66 seats establishes this resolution.

## Available channels

Let $l,u$ be the lower and upper sites. Subtract the fixed mean electric work and two units of separated exchange. The lower sees $M(-1)^l$, $M=1/24$. Its two branches at phase $-\pi/2+q$ are $\pm\sqrt{M^2+\sin^2q}$. The upper has energy $-\cos p$ and velocity $\sin p$. The incoming lower sits at the upper minimum on the even sites. The upper arrives from the left with $p=\pi/2+r$, $0<r<\pi/2$. The total phase is $r$ modulo $\pi$.

Write $x=\sin r$, $y=\cos r$. The energy is $E=M+x$. Use $q$ modulo $2\pi$ to include both folds of the outgoing upper phase $p'=\pi/2+r-q$. Squaring $E-\sin(r-q)$ and equating to $M^2+\sin^2q$ gives

$$
[M+x(1-\cos q)]\sin(r-q)=Mx .
$$

Thus $0<\sin(r-q)\le x$ and the outgoing lower energy is at least $M$. The lower band is excluded for this incidence. With $t=\tan(q/2)$ the equation factors into the unshifted solution and

$$
x(M+x)t^3+y(M+2x)t^2+x(M-x)t+My=0 .
$$

The omitted point $q=\pi$ fails the energy equation. At $M=1/24$ the cubic discriminant times 82944 is

$$
331776x^6+82944x^5+6912x^4-110400x^3-6912x^2-144x-1.
$$

One coefficient sign change and opposite endpoint signs give a single positive root between 0.632853 and 0.632854. Below it there is one negative real root. Above it there are three real roots, exactly one negative by the sign changes at $-t$. The threshold $r\simeq0.685233$ requires a separate zero-current analysis. For the negative root, $q=-\pi+r+s$, $0<s<r$ and $p'=-\pi/2-s$. Positive roots require $0<q<r$, so the upper continues to the right.

## Contact probabilities

Set $n=u-l$ and write the amplitude as $e^{irl}w_n(l\bmod 2)$. In the interior $w_n=z^n f$ solves

$$
(EI-MZ+A/z+A^\dagger z)f=0,\quad
A=(I+e^{ir}X)/2
$$

with $X$ exchanging parities and $Z=\operatorname{diag}(1,-1)$. The upper incident wave has $z=i e^{ir}$ and $f=(1,0)$. At contact the two moves onto occupied sites are replaced by one exchange of the stocks. Its gain is $g=1$ in the experiment. Define $D=(E+1-g/2)I-MZ$. Then

$$
D w_{-1}+A w_{-2}+g e^{-ir} Xw_1/2=0,\qquad
D w_1+A^\dagger w_2+g e^{ir}Xw_{-1}/2=0.
$$

The [solver](scatter.py) takes the four determinant roots. Propagating waves go to the side picked by relative velocity $v=f^\dagger[-i(A^\dagger z-A/z)]f$ for normalized $f$. Decaying waves go to the side where $z^n$ decays. Include the incident wave on the negative side and solve these four contact equations for the outgoing coefficients. The tested matrices are nonsingular numerically. A propagating coefficient $c$ carries fraction $|c|^2|v|/\cos r$. [Independent checks](test_scatter.py) apply every occupied swap in site coordinates and sum currents through separated cuts and the contact.

| $r$ | Reversed upper phase $p'$ | Reversal fraction | Fraction at contact gain $1/2$ |
| ---: | ---: | ---: | ---: |
| 1/18 | −1.585960 | 0.539489 | 0.910372 |
| 1/4 | −1.590338 | 0.575434 | 0.923857 |
| 1/2 | −1.592121 | 0.620446 | 0.938565 |
| 1 | −1.597385 | 0.507231 | 0.719401 |

At $r=1$, another 0.293742 leaves on the negative relative side even though the upper moves right. The lower overtakes it. The two positive relative currents carry 0.149174 and 0.049853. Counting all relative reflection as neutral reversal would contaminate the recoil. At $r=-1/18$ the actual reversed upper accompanies a lower-band excitation. The positive-incidence restriction matters.

## Inverting the neutral readings

Sort the outgoing upper by its own signed velocity. On separate incoming and outgoing samples the receiver interferes the free upper wave with its one-site translation in two quadratures. Measure $-\cos p,\sin p$ on incidence and $-\cos p',-\sin p'$ on reversal. These means give $x,y,x'=\sin s,y'=\cos s$. The ideal lead observables commute with the velocity sign. The energy equation yields

$$
M=\frac{1+yy'-xx'}{1/x'-1/x}.
$$

With $2^{29}$ independent trials per setting and quadrature for each direction, the [simulation](scatter.py) keeps both signs and every other outgoing event. For each of 16 signed means, condition on the number $n$ reaching that detector and use radius $\sqrt{2\log(4800)/n}$. For eight acceptance fractions use half that radius on the full sample. Allow $10^{-10}$ extra numerically. The joint coverage is at least 99%. The quoted unit-gain range intersects the four count intervals. Replacing the numerator by the continuum backscatter factor 2 gives mutually disjoint intervals at the first and fourth settings.

More generally put $D=x-x'$ and $B=(xy'+x'y)^2/D$. The upper-branch energy equation at unknown charged gain $J$ gives $D=J^2B-2M$. The first two readings bound $J^2$ between 0.9743 and 1.0308. Both held residual intervals include zero. Repeating the fit with $B=(r+s)^2/D$ gives held residuals above 0.011 and 0.310. The experiment resolves an energy difference on a periodic guide. It supplies neither an additive physical momentum nor an energy above a common vacuum. A particle assignment and a transfer to finite arriving packets require additional comparisons.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.scatter
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_scatter.py
~~~
