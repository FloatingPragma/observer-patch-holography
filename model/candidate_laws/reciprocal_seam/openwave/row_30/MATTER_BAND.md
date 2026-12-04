# A neutral material wave on the periodic screen

A load-one upper weak stock and a vacancy both read zero electric charge. An observer can distinguish them by their loads. Place one such stock on the periodic two-owner screen of the Maxwell experiment, keep a single shared stock register at each owner and open all three incident material bonds. No individual swap or turn is scheduled during flight. The generator is the sum of the calibrated weak-stock contrast and odd-exchange terms over those bonds. The periodic wiring, common exposure and single-stock preparation specify this comparison. The archived sharp primary sweep on these two stock labels would give quiet outcomes at every comparison. [Screen construction](../row_29/wave_clock.py) · [Material generator and calibration](../../particles/standard_model/CONJUGATE_RELEASE.md) · [Native electric exchange and ordinary service](../../electric.py)

## What oscillates?

Each cell has owners A and B. In cell coordinates $(m,n)$ the three partners of A are B at $(m,n),(m-1,n),(m,n-1)$. A swap transports the upper without changing any electric pointer. An incident bond contributes $8+1/2$ on the diagonal and $-1/2$ for the hop. Every other bond holds two vacancies and contributes zero. Thus $H=E_0I-A_{\rm graph}/2$ with $E_0=51/2$. This uses the commissioned continuous material exposure. It requires the three bonds of an owner to act on the same stock. Three independent port registers would give a different operator.

Write $u,v$ for the phases per primitive translation. With amplitudes proportional to $\exp[i(um+vn)]$ and $f=1+e^{-iu}+e^{-iv}$, the free material generator gives

$$
H(u,v)=
\begin{pmatrix} E_0 & -f/2 \\ -\bar f/2 & E_0\end{pmatrix},
\qquad E_\pm=E_0\pm\Omega,\qquad \Omega=|f|/2 .
$$

Launch on the A owners in this translation mode. A terminal load measurement gives the stock on B with probability $\sin^2(\Omega t)$. At $f=0$ it stays on A. The contrast between the A and B probabilities oscillates at the full splitting $2\Omega$. Half of that measured beat gives the positive frequency of the material envelope relative to $E_0$. Adding a constant to the whole material generator preserves these occupation readings. At either zero of $f$ the two matter energies coincide at $51/2$ on the calibrated generator. The global minimum over both bands is 24 on the uniform lower branch.

Both bands obey a second-order equation on each sublattice. Multiplying the free amplitudes by $e^{iE_0t}$ removes the common phase. The square of $2(H-E_0 I)$ on either sublattice then has on-site coefficient three and coefficient one on its six translated neighbours, at offsets $\pm(1,0),\pm(0,1),\pm(1,-1)$. The complete native matrix on 288 owners reproduces both columns at all 144 translation settings. A separate integer-stencil test checks every pair of addresses on an odd-period screen. [Finite results](matter-band.json) · [Seam columns](matter_band.py) · [Independent controls](test_matter_band.py)

## Massive and flat transverse sectors

Fix a transverse phase $-\pi\le v\le\pi$ and write $b=2\cos(v/2)$ and $p=u-\pi-v/2$. In these conventions the band edge occurs at $p=0$. Define $g=|1-b|/2$ and $c_v^2=b/4$. The exact frequency at every allowed translation is

$$
\Omega^2=g^2+4c_v^2\sin^2(p/2).
$$

It follows directly from $f=e^{-iv/2}(b-e^{-ip})$. Once the transverse phase and the longitudinal carrier $\pi+v/2$ have been removed from the amplitudes, the native dynamics gives the lattice Klein–Gordon equation $\ddot\phi_m=c_v^2(\phi_{m+1}-2\phi_m+\phi_{m-1})-g^2\phi_m$. The original periodic boundary conditions select the permitted $p$. A ring can sample the exact band edge only when its required translation phase closes. For $|p|\le\pi$ the continuum squared frequency $g^2+c_v^2p^2$ exceeds the lattice value by at most $c_v^2p^4/12$.

At $v=0$ and $v=\pi$ the gap has the same value $1/2$, although the two preparations transport load differently. At $v=\pi$ destructive interference leaves one dimer per longitudinal cell. A launch on A in column zero can reach B in column $-1$ and nowhere else. At $v=0$ other columns acquire positive load probability under the same exposure. At $v=\pm2\pi/3$ the gap vanishes. The full band has exactly two inequivalent zeros because three unit phasors can sum to zero only as an equilateral triangle. The isolated periodic screen realizes both when its period is divisible by three.

## A common continuum speed and a finite error bound

Near either zero, write $\delta u,\delta v$ for the two changes in primitive phase. To first order, the envelope frequency is $\sqrt{\delta u^2+\delta v^2-\delta u\,\delta v}/2$. The absolute error is at most $(\delta u^2+\delta v^2)/4$ by $|e^{-ix}-1+ix|\le x^2/2$. The two-dimensional excitation is gapless at the cone.

Choose the positive-$v$ cone and scale $v=2\pi/3+a\eta$, $p=ak$, with exposure in the scaled clock $\tau=at$. Here $a=2\pi/N$ sets the refinement in translation phase for a screen with $N$ cells per axis. The observer selecting a fixed transverse offset $\eta$ and varying the longitudinal mode $k$ sees the common limiting relation

$$
\left(\frac{\Omega}{a}\right)^2\longrightarrow
\frac{3\eta^2}{16}+\frac{k^2}{4}.
$$

Across all fixed transverse offsets the longitudinal speed is $1/2$ in these translation and exposure units. The effective mass term is $\sqrt{3}|\eta|/4$. The two-dimensional massless cone accounts for this transverse energy. Changing the prepared transverse mode changes the one-dimensional gap.

The estimate holds uniformly for the retained bounded modes. As long as $v$ stays in the principal interval, the absolute error in the displayed **squared** frequency is at most

$$
a\left(\frac{|\eta|^3}{8}+\frac{|\eta|k^2}{4}\right)+\frac{a^2 k^4}{24}.
$$

Indeed $|b-1|\le a|\eta|$ and $|b-1+\sqrt{3}a\eta/2|\le a^2\eta^2/4$. Factoring the difference of the squared gap terms gives the first term of the bound. Applying $0\le x^2-\sin^2x\le x^4/3$ to $x=ak/2$ and using $0\le b\le2$ gives the other two. Thus the finite charts impose a testable error on the continuum interpretation. For example, at $k=3$ the two offsets $\eta=-2,+2$ give squared frequencies 3.394758 and 2.503291 on 48 cells per axis. They give 3.055863 and 2.942531 on 384 cells per axis. Their common limit is 3. The $\eta=0$ control approaches $9/4$. The receipt includes three longitudinal modes, both offset signs, zero offset and four refinements. [Refinement register](matter-band.json)

This comparison establishes a freely evolving neutral material envelope, an exact finite longitudinal equation and its controlled scaling limit. Converting the screen translations to physical momentum, the exposure to proper time or the transverse detuning to an intrinsic rest mass requires additional comparisons. The deposited camera geometry and the periodic tangent have separate boundary conditions.
