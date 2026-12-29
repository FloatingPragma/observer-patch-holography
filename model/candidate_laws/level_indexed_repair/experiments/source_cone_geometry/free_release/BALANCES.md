# When two balance readings certify inward fall

At a registered shell, let observers independently establish its areal radius $r=\sqrt{A/(4\pi)}>0$, a static round description $ds^2=-w\,dT^2+dr^2/f+r^2d\Omega^2$ with $w,f>0$, and a freely released probe initially at rest. Use units with the calibrated signal speed equal to one. The probe’s own proper time is $\tau$. The predicted reading is the **inward acceleration in areal radius**, $a=-d^2r/d\tau^2=fw'/(2w)$ at release. If observers instead record static radial rod distance $d\ell=dr/\sqrt f$, their reading at that instant is $a/\sqrt f$. A freely falling accelerometer reads zero proper four-acceleration.

Use the paper’s zero-cosmological-term exterior. In the orthonormal rest frame define $R=r^2G_{\hat0\hat0}=1-f-rf'$ and $P=r^2G_{\hat r\hat r}=f-1+rfw'/w$. An observer with independently registered radial rapidity $s\ne0$ has $t=\sinh^2s>0$ and reads $B=(1+t)R+tP$. This uses the static frame’s vanishing time-radial component. The rest and moving balances constrain these quantities at the **same shell and preparation**, including uncertainty in the vacuum stress and in the conversion of the measured balances to these dimensionless components. Let an independent source and interior calibration bound $|m-\mu|\le e_M$, with $m=r(1-f)/2$ and mass length $\mu=M/(4\eta)$. The paper obtains $M=\int\rho\,(dr/d\ell)\,dV$ with a regular centre. In particular, determining $\mu$ from the very fall being tested would leave this premise open.

If $|R|\le e_0$ and $|B|\le e_1$, the verified bound is

$$
\left|a-\frac{\mu}{r^2}\right|
\le \frac{e_M}{r^2}+\frac{e_1+(1+t)e_0}{2tr}.
$$

The identity behind it is $a=m/r^2+[B-(1+t)R]/(2tr)$. The sign is strictly inward whenever $\mu>e_M+r[e_1+(1+t)e_0]/(2t)$. Zero errors give $a=\mu/r^2$. If the calibrations give intervals for $r$ or $t$, the sign test must hold throughout those intervals. As a control, constant $w$ on the same $f=1-2\mu/r>0$ gives $m=\mu$, $R=0$ and zero fall. Its moving balance is $B=-2t\mu/r$, which a sufficiently precise second observer can exclude.

A moving observer can be chosen before looking at the fall. With errors valid at its selected rapidity the sign criterion is equivalent to $e_0+e_1<t[2(\mu-e_M)/r-e_0]$. If the bracket is positive, it gives the minimum required sensitivity in $t$ as a strict threshold. If the bracket is zero or negative, a larger boost alone cannot certify attraction with these error bounds. For example, at a verified $t=3$ the mass margin needed is $e_M+r(e_1+4e_0)/6$. These conditions determine experimental resolution; the reference-law runs have yet to supply the calibrated physical errors.

### A common cosmological term can be left unknown

Compare an ordinary source and a reference on independently matched shells at the same areal radius and radial boost. Brackets below mean the source reading minus the reference reading. The same algebra bounds $|[a]-\Delta\mu/r^2|$ by the right-hand side above using only $|[m]-\Delta\mu|\le e_M$, $|[R]|\le e_0$ and $|[B]|\le e_1$. These three bounds must come from independent source, resting and moving measurements on the two preparations. The differential test allows an unknown common cosmological term.

For example, a static round exterior with $f=1-2m_s/r-\Lambda r^2/3$ and $w$ proportional to $f$ has $a=m_s/r^2-\Lambda r/3$. The common term cancels at matched radius even if both absolute accelerations are outward. An inward source-induced change and absolute inward acceleration are different observations. A change of the background term between preparations or a mismatch of areal radii needs its own bound. Equal screen labels alone leave areal-radius matching open. The calculation uses no adjustment to a screen constant.

[Paper theorem and physical premises](https://github.com/FloatingPragma/observer-patch-holography/blob/185db38c7c/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3469) · [Lean certificate](ExteriorBalance.lean)

[Two optical readings and a held release on a third shell](HELD.md) describe complementary tests for OW-27 and OW-28 using the same calibrated motions.
