# Does a moving charge help predict a distant circulation?

**1 · Retrospective comparison.** Keep the [five single early
sources](EARLY_PLAN.md) and their two numerical forecasts,
including 1130007. The far tests without this restriction
are known. Fix the following weights and tests before scoring
circulations. Use delays 33 through 64 only, all actual
opening means in the shared survey at 0, verified at 1279.
Align the originating reference labels, one interval
$\pi/(6\log 3)$ each.

Use all rings with every edge at least 12 screen steps from
the source, and the subset where no supporting home participates
in **any** transfer from delay 32 through 63 inclusive. Each
opening measures the preceding close. A constant load can
also be nonunit. Use one fixed mask for all 32 targets.
Do not require an absence of movement elsewhere.

**2a · Test the far field.** For each of the recorded, omitted,
advanced, delayed and reversed forecasts use the central electric
opening prediction. Write $A$ for the oriented edge by ring
matrix with entries $0,\pm1$. For each target $t$ and contrast
$d$ below, round $1024 A^\top d_t$ to the nearest integer on
the retained rings and set it to zero elsewhere. Multiply by
32 and subtract the 32-label sum, then apply $A$ to return
to edges. Call these integer weights $w_t$. Check exact zero
sums per edge and exact zero net divergence at each home
at every label.

Use $d=p$ for the full forecast and $d=p-q$ for each
alternative. Compute $C=w\cdot Y$, $B=w\cdot w$ and the
meter error $\sqrt{3B}$. Test zero and $w\cdot p$ with
the first weight. For each alternative weight test $w\cdot p$
and $w\cdot q$. Use total error 0.01 across 5 histories,
two masks, two numerical implementations and ten two-sided
tests each. Give a positive decision only if both calculations
agree with a numerical forecast gap below 0.1 detector errors,
the recorded forecast passes and the respective zero or
alternative is rejected in the predicted direction. Keep nulls.

**2b · Physical consequence if the flux and optical premises hold.**
Bound the squared signal and the six-direction area-weighted
focusing sum with the first weight using the same
[finite inequality](../propagation/FOCUS.md). Show exactly
which classes of offset and gradient readings are removed.
Do not assign the whole contrast to the selected transfer.
No geometry of the beam apertures or gravity coupling has
been measured by this calculation.
