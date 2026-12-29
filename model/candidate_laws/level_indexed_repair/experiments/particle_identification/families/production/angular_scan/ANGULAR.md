# Recovering three masses from two angular scans

For the same calibrated sector, let $F$ be the forward yield and $S_\perp$ the right-angle yield, both in the massless single-species **forward** unit at that energy. A species of speed $b=\sqrt{1-4m^2/W^2}$ contributes $b(1-\tfrac12 b^2\sin^2\theta)$. Hence $F=\sum b$ and $K=2(F-S_\perp)=\sum b^3$. Two calibrated finite-aperture integrals with linearly independent constant and $\sin^2\theta$ responses suffice to extract these coefficients. The angular law assumes an incoherent transverse vector-current helicity mixture, spin-summed final states, and controlled incoming kinematics. [PDG differential cross section, equation 51.2](https://pdg.lbl.gov/2024/download/db2024.pdf#page=276)

Measure both coefficients at $W$ and $V>W$. At $2V$ only a calibrated forward reading is needed. If $F(W)>2$ and $F(2V)<4\sqrt3/2$, exactly the **same three** species are open at $W$ and $V$. Each one at $V$ contributes at least $\sqrt3/2$ at $2V$. Apply the strict cuts to the joint uncertainty intervals. Put $r=W^2/V^2$, $a=1-r$. Each squared speed changes from $b_i^2$ to $a+r b_i^2$.

Let $E=\sum_{i<j}b_i b_j$ and $P=(F^3-K)/3$. The product of all three speeds is $FE-P$. Use primes for the readings at $V$ and write $C=(F'^2-3a-rF^2)/2$. Summing the three squared speeds gives $E'=C+rE$. Summing pairwise products of their **squares** gives
$$
(C+rE)^2-2F'^2(C+rE)+2F'P'
=3a^2+2ar(F^2-2E)+r^2(E^2-2F^2E+2FP).
$$
The $E^2$ terms cancel. The coefficient of $E$ after subtraction is $r(a+rF^2-F'^2)\le-8ar<0$: each $b_i'b_j'\ge a+r b_i b_j$ by squaring. Thus there is a unique $E$. The roots of $x^3-Fx^2+Ex+P-FE$ give the unordered speeds including multiplicities. Require three admissible roots in $(0,1]$ and test the reconstructed rates against both upper-energy coefficients. Their rest energies are $(W/2)\sqrt{1-x^2}$. With errors, retain every root set compatible with all the rate intervals. Close roots can have large relative mass uncertainty even when the coefficient bound is strong. [Verified algebra](Inverse.lean) · [Exact planted examples and inverse](check.py)

Using the PDG inputs, the Born targets at 4, 8 and 16 GeV satisfy the count test. A massless lightest species with middle mass about 105.65961 MeV and an adjusted heavy mass can reproduce both 4-GeV values **exactly**. Its forward predictions differ by only $5.55\times10^{-12}$ or less at 8 GeV and $1.16\times10^{-12}$ or less at 16 GeV in these units. In the 1.5-MeV window the ordinary lightest species instead gives a forward yield near 0.732; a massless one would give one. The [separated threshold windows](README.md) avoid depending on the tiny high-energy difference.

The Lean certificate checks the symmetric-polynomial reduction and the forward-gap bound. The Python replay includes rational planted spectra, coincident masses, a massless control and the high-energy numerical ambiguity. These are instrument predictions on a qualified current.
