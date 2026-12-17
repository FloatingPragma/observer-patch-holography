# A phase clock and a local action reading at the source pair

[Plan](DELIVERY_PLAN.md) · [Native pulses and trials](phase.py) · [Receipt](phase.json) · [Tests](test_phase.py) · [Eight homes and words](README.md)

**2a · What returns.** On three recorded choice sequences, D and B recover a quarter-turn after every simultaneous exposure on the four pairs. They also recover how the excitation price divides between the remote contacts by varying **only which pairs receive one visit**. The same endpoint readings recover all three angular means without a herald after launch. Forgetting the starting endpoint loses the phase.

**2b · What this fixes.** The dial calibrates an exchange phase per controlled comparison. The three measured radii distinguish this dial from an unaliased static clock that advances in proportion to the de Sitter lapse at equal central durations. Proper duration per comparison remains open.

## Registration

Use [World fork 204](../sky/METRIC.md) of the reciprocal seam law, Level 202 shot 0. The [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 is `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [111-home extract](../returns/sites.json) SHA-256 is `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. Add 1600534000 to D,B,A,C,X,Z,U,T = 782,777,730,731,728,776,729,550. The archive gives D. The experiment is a simulated follow-up on fresh copies with those enrolled contacts and the first three complete 64-round choices in [the radial receipt](receipt.json).

Clear U,T by the [five opening transfers](path.py). Retain the sharp D or B primary. On AC route its sharp endpoint to A, then prepare the symmetric AC sign by two empty-helper tests. Their respective first failures are $1/4,1/4$ per attempt. The remaining half succeeds. Retry only **before** starting the word. The receipt counts opening and AC misses separately. No reset, herald, position check or replacement intervenes in the measured return.

## Complete dial

Let $d_j$ be the four normalized pair differences, $P_j=d_jd_j^\dagger$ and $P=\sum P_j$. The oriented fields along DB, BA, AC, CX, XZ, CU, UT are $0,0,0,0,1,0,-1$. For each nonempty mask $S$ of DB, AC, XZ, UT the script checks the [disjoint generator](../../../../../SPEC.md#release-and-detection) on all eight words,
$$
 A_S=\epsilon I+2k\sum_{j\in S}P_j,\qquad \epsilon=2/108,\quad k=\pi/4.
$$
Each active layer pays the field term once. The script exponentiates that generator directly. It includes the same field on every preparation, path, inverse and analysis pulse.

Apply a complete recorded word $W$, then $m$ disjoint visits, then reverse the word using three visits for each original pulse in reverse order. For length $L$ the physical inverse is $e^{-4iL\epsilon}W^\dagger$. Complete paired moves and local phase turns commute with $P$. This follows for each paired move because its two like-rail swaps commute and preserve the even and odd combinations together. A single unfinished move can lose $1/4$ of the odd weight on the initial odd pole. With all four pairs active, the result is
$$
 e^{-i(4L+m)\epsilon}\big[I-P+(-i)^m P\big].
$$

Ask D and B which seat is occupied, or first apply three DB visits and then ask. Score the starting seat $+1$, its partner $-1$, every nonreturn zero. Call the respective means $Z,Y$. The signed phase is $C=Z+iY=i^m$ on **either** sharp BD launch. A third independent X analysis on that pair measures mean exchange $k(1-X)=k$. The prepared AC branch gives $Z=Y=0$, $X=1$ on AC for every $m$. Bare sharp AC instead gives its own quarter-turn. The register remembers the arm and starting seat on every trial. Without the D/B orientation, equal D and B populations cancel even on a perfect return.

For BD fraction $p$ the registered phase visibility and mean exchange in units of $k$ both equal $p$. The three $p=1/2$ visibility estimates are 0.499946, 0.500000, 0.499939. These are stratified averages of the separate launch banks. The sign of the rotation follows from Y. The principal $m=1$ reading measures $2k$ modulo $2\pi$. Exposure counts alone cannot distinguish additional full turns or supply a proper time.

## Local sector test

For one exposure on a subset $S$, allow an unknown common phase $\theta$ on those odd modes. Write
$$
 h_S=2\sum_{j\in S}|\langle d_j,W e_D\rangle|^2.
$$
The B launch has the same weights. The even half returns exactly, and the odd return amplitude relative to that half is $1-h_S+h_Se^{-i\theta}$. Thus the measured records obey
$$
 C=1-h_S+h_Se^{i\theta},\qquad
 \Pr(\text{outside DB})=(1-|C|^2)/2.
$$
For nonzero contrast they separate frequency and exposure,
$$
 h_S=\frac{(1-Z)^2+Y^2}{2(1-Z)},\qquad
 \theta=2\operatorname{atan2}(1-Z,Y) \pmod{2\pi}.
$$
At the quarter-turn, $h_S=Y=1-Z$ and the missed fraction is $h_S(1-h_S)$. Both readings include every trial. This is the exchange mean in units of $k$ on just those contacts before the inverse, verified against the actual generator. In particular the first word allocates 0.212708, 0.001221, 0.240021, 0.546051 to DB, AC, XZ, UT. The charge fields never change.

Append each [angular analyzer](path.py) to $W$ before the hold and reverse it along with the word. Expose only DB and AC together. On the odd subspace the analyzer takes the selected two rows to the positive sign of the corresponding axis. The three coordinate readings are therefore **$Y-Z$** for these three experiments. The tests independently reconstruct them from the four logical amplitudes. No elapsed time or radial weighting entered their inference.

| Recorded sequence | D phase at one visit | Radius from masks | Required common factor if phase follows lapse |
|---|---:|---:|---:|
| 1 | 1.570864 | 0.751807 | 2.3754–2.3893 |
| 2 | 1.570862 | 0.857188 | 3.0348–3.0659 |
| 3 | 1.570752 | 0.773999 | 2.4728–2.4887 |

Each of 297 analyzer banks uses $2^{28}$ simulated starts drawn as aggregate counts. For each three-category frequency take $e=\sqrt{\log(2\cdot10^4/10^{-6})/(2N)}$. Hoeffding and a union bound cover all frequencies simultaneously except with probability $10^{-6}$. The signed component error is at most $2e$. The complete dial angle error is at most $\arcsin(2\sqrt2 e)<0.000595$ radians. Its largest observed circular error over $m=0,\ldots,8$ was 0.000157 radians. For a masked dial the angle bound is twice the arcsine of $2\sqrt2e/|1-\widehat C|$, up to 0.711 radians on the weakest single contact. The radius error is at most $4\sqrt3 e<0.001457$. The table propagates these bounds.

## Controls and limits

* Insert a fair private choice of zero or two extra simultaneous visits before the measured pulse. The odd weight and **every** angular reading in that sector are unchanged, but losing the choice erases the phase. Sharply recording the occupied seat after the word preserves the total exchange mean on a BD copy as well. It produces nonreturns of 0.674–0.699 at the first visit instead of zero. The joint clock test separates these histories.
* The last column tests $\theta=\Omega\sqrt{1-r^2}$ for a shared positive $\Omega$ on an unaliased branch. No value fits all words. This rejects an identification of one simultaneous visit with one equal central duration under that particular spatial and clock interpretation. The source-end echo may compare centrally scheduled actions, and a local proper period can require a different comparison. Neither the de Sitter hypothesis nor a clock at an independently identified point is tested without that correspondence.
* The action obtained from the signed returns belongs to a selected disjoint exposure. The inverse and selectors are real interventions. Conservation at word boundaries does not remove their activation costs. A physical stress inference still needs an independent proper-time or energy calibration and an identification of the measured support with the corresponding physical cells and frames. These are comparisons of reproducible launches.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.scatter
.venv/bin/python -B -W error -m "$m.phase" --write
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "${m//.//}/test_phase.py"
~~~
