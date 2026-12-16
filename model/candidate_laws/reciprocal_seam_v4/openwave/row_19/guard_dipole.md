# One angular window distinguishes the two hidden sources

**At the same survey radius and epoch, two angular bins recover the energy inside.** The [scalar averages](sky_source.md) coincide. At \(w=1/8\) the new yes rates are .50000571710 and .50000285855. The method needs a known angular margin. The [two-epoch dipole](sky_dipole.md) works with a linear direction score through the pulse centre without that extra margin.

[Rates](guard_dipole.json) · [Replay](guard_dipole.py) · [Checks on every occupied bin](test_guard_dipole.py)

## 2a · What to keep

Use the same prepared E,D paths, appointments and [source menus](sky_source.md). Four copies have radii \(R=(0,0,1/2,1/2)\) or \((0,1/4,1/4,1/4)\). Draw one uniformly without revealing its radius. Use isotropic shell orientation and an independent uniform survey direction. The cosines x to the survey axis and y to the shell displacement are then independent uniform on \([-1,1]\) for \(R>0\). Use the nearest sweep to
\[
 s=m(1-wx+Ry),\qquad s_i=1/8+i/N,\quad N=960.
\]
At \(m=1/2\) take the two [sign reports](../row_26/sky_clock.md) at that same selected stop, with the same hidden sign and independent tap draws. Each path counts two continuing writes per sweep from its own preparation. One survey epoch uses many stops across fresh copies. The common label scale, directions, placements and additive sampling are supplied.

Let \(Z=+1\) for agreement and \(-1\) otherwise. For \(a=2/3\) score
\[
 Z\,s_i^k f_a(x),\qquad
 f_a=(1-a)/a\ \text{on }|x|\le a,\qquad f_a=-1\ \text{outside}.
\]
All scores have absolute value at most one. A binary report uses yes probability one half of one plus the score. Retain all trials, including blank answers. For L copies with common measured blank probability c of a single guide pair and yes frequency p, report
\[
 \boxed{\,\frac{4 L N^2 m w}{c^2}\frac{a}{1-a}(2p-1)\,}.
\]
For \(k=0,1,2\) this reads the enclosed sum of the price, energy and second clock moment respectively. The same raw sign and direction records suffice. If c differs across copies, normalize before pooling.

## Why it works

Suppose every signal bin, including its edges, has \(|s/m-1|\le\delta\). On an interior shell with \(R+\delta\le aw\), at each y the bin's x interval lies inside the window. Its probability is \(1/(2Nm w)\). On an exterior shell with \(R\ge w+\delta\), at every x the y interval has the same length. Its contribution vanishes since \(f_a\) has zero angular mean. Thus each interior bin receives exactly its required weight by the [sign identity](../row_26/signed_marks.py) \(\mathbb E[Z\mid i]=\pi c^2 h_i^2/(2N^2)\). The result is the sum of \(\pi\sum_i s_i^k h_i^2/N\) over interior copies. Neither angular inversion nor a symmetric pulse is required.

For fixed \(a\ge1/2\) this is the largest positive plateau among angular scores bounded by one that are constant inside the window and average to zero. A plateau of height b contributes \(ab\), and the remaining directions can subtract at most \(1-a\).

For **any real primitive supported on sweeps 348–378**, the centred difference has support in 347–379. Here \(\delta=13/320\). All three w values \(1/16,1/8,3/16\) work on both menus. All selected stops fit inside the 770-sweep guide. The energy is 27.62439 versus 13.81219 for the wide pulse and 39.93441 versus 19.96720 for a coherent overlap with a displaced pulse. The six-sweep translation multiplies energy by 81/80 while leaving price fixed. At \(w=1/8\) errors below .0000014 per yes rate distinguish the two wide-pulse forecasts at fixed calibration. No achieved precision is claimed.

**A displaced interior.** At \(w=1/8,R=1/16\), choose \(a=.85\) in advance. Then \(R+\delta<aw\), and the wide-pulse reading is 13.81219. Using \(a=.5\) clips the support and gives 11.14309. No extrapolation through a shell intersecting the observation band is justified.

## Keep the linear dipole instead

At \(m=.53,\ w=1/8\) and \(R\le1/32\) or \(R\ge1/4\) on the tested menus, all signal bins fit strictly within \(|s/m-1|<|R-w|\). For an interior bin, x now has conditional mean \((m-s_i)/(mw)\), by averaging first over the bin and then over y. On exterior bins its mean is zero. Use score
\[
 \frac{Z x s_i^k}{52(m-s_i)}
\]
on 347–379, zero elsewhere, for \(k=1,2\). The bound \(s_i/(m-s_i)<52\) holds on that range. The multiplier on \(2p-1\) becomes \(4 L N^2 m^2 w^2\,52/c^2\). The same enclosed moments result. The division loses sensitivity as m approaches a signal label, and is undefined at coincidence. Differencing two epochs avoids it.

**2b · Scope.** These are follow-up comparisons of signed source records with a supplied delay and orientation rule. They distinguish contributions to an additive enclosed source. They supply no measured clock response to that source, physical placement of galaxies, excess attraction, or deflection of light.
