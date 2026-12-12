# Do two freely moving sharp stars attract?

Two distant copies of the [neutral mobile carrier](../NOTE.md) give the same landings as two isolated releases up to errors smaller than every inverse power of the separation. This holds through exposures proportional to $R^{3/2}$ for packets prepared at rest in the lowest band. A fixed inward $1/R^2$ acceleration would already change their separation by a finite fraction on that scale.

There is a second, static result. The correction to the separated channel from virtual changes of the internal structure has an **exponential bound**, including arbitrarily many exchanges. Moving the carriers together until they touch can give a large energy saving. Motion into a collision, exchange of stocks and binding after contact are separate questions.

[Native columns and bounds](locality.py) · [Results](readings.json) · [Independent checks](test_locality.py) · [Lean scalar estimates](Channel.lean)

## One hand and two copies

Take the same material exposure as in the [one-body calculation](../NOTE.md#the-comparison-and-its-scope). Two sets of stations pool stock locations and electric changes. Compare the four positions near each station in a joint release with the corresponding positions in two separate releases. The stations run equal exposures, with no check of contiguity along the way. A terminal failure to find four on each side counts as an outcome. The comparison uses the regular honeycomb, one Bravais pitch for the distance unit and the commissioned exchange hand. These units have no proved transfer to proper distances or clock rates in three dimensions.

Each carrier starts with one lower and three distinct colours in the symmetric sum of their permutations, in a background of vacancies. The field consists of sharp integer electric strings. Use **every** contact of
$$
 H=\sum_{ab}\left[(1-S_{ab})/2+8(n_a-n_b)^2\right]+\sum_e E_e^2/18 .
$$
No stock, string or position is held during release. The propagating field advance stays parked throughout. In particular a long-range minimum field is never selected afresh after an exchange. This experiment tests only this material Hamiltonian. It leaves open a force mediated by propagating fields or by a different effective geometry.

Use the one-star component of the [band proof](../NOTE.md#isolation-of-a-moving-band-on-the-full-graph), including arbitrary reachable strings. Call its operator $H_1$ and its spectral bottom $e$. The infimum belongs to zero momentum by taking moduli in the Bloch fibres. Compare the genuine eight-stock $H$ with
$H_0=H_1\otimes I+I\otimes H_1$.
The two labels in the latter calculation denote separate runs. In the joint run the stations identify the carriers spatially. There is no tag forbidding an eventual exchange.

### Direct check of the preparation and detector

On the four single-star openings with the lower at the centre or at each leaf, use amplitudes $34(5,4,4,4)$. Add all six vacancy exits per opening with the parent amplitude divided by 34. This choice lowers a variational upper bound. Use the actual electric record after each move. The resulting 28-term trial gives
$$
 e\le 29859/581=51.39242685\ldots .
$$
On two such stars the [replay](locality.py) compares all 784 complete columns with the independent sum, including every outgoing edge, on each of two separated placements. The agreement is exact. Within each disjoint inventory, colour exchanges have eigenvalue one and electric writes are colour independent. Thus one common colour suffices for these columns. The [tests](test_locality.py) also expand all 36 colour orders for a pair of leaf openings. In the contact control the two canonical stars have one touching pair of leaves. Their work relative to the two blanks changes by $-50/3$. Two occupancy mismatches and two half exchange costs disappear. The new bond costs $1/3$ because equal colours occur in one third of the 36 orders and swapping different colours changes the two inventories. Removing the mismatch price gives $-2/3$ and reversing it gives $+46/3$. A contact saving by itself says nothing about the power at long range.

Read the right centroid $X$ projected along the baseline. For addresses $(s,i,j)$ its value in pitches is the sum of $(2i+j+s)/8$ over the four right holdings. At openings separated by 8, 13 and 23 pitches, $\ddot X=0$ exactly and the sudden kick curvature is $17/9296$ at all three. For a real normalized opening $v$ the replay uses
$$
 \ddot X=2\langle Hv,XHv\rangle-2\langle Hv,HXv\rangle,
 \qquad K=-\sum_{ij}v_i H_{ij}v_j(\Delta X)^2.
$$
A planted diagonal price $W=-1/(X_B-X_A)$ shifts the acceleration by $\sum_{ij}v_i H_{ij}v_j\Delta X\Delta W$. Only the values on the opening enter. Then $-R^2\ddot X/K$ gives 1.000247, 1.000093 and 1.000030. The instrument resolves the intended effect on this changed generator. These computed means check the reader on the finite trial, which differs from the true band packet. The next two arguments address higher orders and the actual band.

## A static estimate with every virtual excursion included in its channel

Let $D$ be the graph diameter of all stock sites and endpoints of nonzero strings of one carrier. One hop changes $D$ by at most one. Any disappearing point has a surviving neighbour on that bond, and the same holds in reverse. Each one-body row has at most twelve nontrivial contacts with amplitude $-1/2$. The hopping norm is at most 6 for one carrier and 12 for two.

**Exterior bound.** On $D>18$ use the [one-body exterior estimate](../NOTE.md#isolation-of-a-moving-band-on-the-full-graph) $H_1\ge 51.481$ as a principal restriction. Indeed a connected occupied support has diameter at most three. With squared string norm below sixteen, at most fifteen edges are present. Unless there is a disjoint electric cycle their endpoints have joint diameter at most eighteen including the stocks. A disjoint cycle adds at least six to the string bound. Norm squared at least sixteen already meets the same bound. The disconnected and exit estimates are unchanged by restriction.

Let $P_0$ keep **both** diameters at most 42 at any positions. Its complement $Q_0$ has at least one expanded carrier. For a vector there split by the two multipliers $\sin\theta,\cos\theta$ with
$$
 \theta=\frac{\pi}{48}\min(24,\max(0,D_A-18)).
$$
On the first part A is exterior, on the second B is exterior. The two squared multipliers sum to one. In the sum of the two quadratic forms each hopping element acquires $\cos(\Delta\theta)$. Only A hops change it, so the error is bounded by $6\pi^2/(8\cdot24^2)$ times the squared norm. Consequently, at **any real energy** $z\le 2e+1/200$,
$$
 Q_0(H_0-z)Q_0\ \ge
 \left(51.481-e-\frac{6\cdot10}{8\cdot24^2}-\frac1{200}\right)Q_0
 \ \ge\ 0.07 Q_0 .
$$
All inverses below act on the indicated subspaces. This is a gap for an excursion outside the retained channel. The joint spectrum may have lower levels.

**Identification.** Use cell addresses $(s,i,j)$ as in the [carrier](../../../../../operational_coarea/star_transport/carrier.py). With anchors at $i=0,R$ put $m=\lfloor R/2\rfloor$. Keep configurations with every support point of A at $i\le m-2$ and of B at $i\ge m+2$. On these configurations let $J$ unite the holdings and add the disjoint fields. Else let $J=0$. The kept records recover both factors uniquely, so this is an isometry there. Each side's symmetric sum over colours can be embedded separately, even if the two inventories later intermingle.

Write $Q=J Q_0 J^*$, $P=1-Q$. Thus **every** close encounter across the two groups, inventory outside the separated sectors and entry into the intervening strip is retained in $P$. The compression to $Q$ agrees with the corresponding principal restriction on the independent runs, and inherits the 0.07 gap. Neither the strip nor the projections modify $H$. The defect $L=HJ-JH_0$ cancels identically except on columns crossing the identification boundary in one step. All diagonal prices on the kept side add exactly when equal-charge colour exchanges are grouped as whole terms. Those internal terms annihilate the symmetric factor. They also annihilate the image of $Q$, so $P H Q$ has norm at most 12 even with explicit colours. Hence $\|L\|\le24$ from the two hopping bounds. A hop moves the extreme cell index by at most one.

**Eliminate the expanded configurations.** Use the exact Schur complement
$$
 K=P(H-z)P-PHQ[Q(H-z)Q]^{-1}QHP
$$
and its independent counterpart $K_0$. Let $S\le P_0$ keep both supports within $r$ cell indices of their respective anchors. For $d=m-2-r>1$ the columns of $L$ are at least $d$ product hops from $S$. Then
$$
 \boxed{\|(KJ-JK_0)S\|\le
 24(1+12/0.07)(12/0.015)(10/11)^{d-1}.}
$$

First take finite-support inputs and extend the bounded difference by density. The unbounded electric price is diagonal, and $J$ on its kept subspace preserves that price exactly. For a unit vector $v$ in $S$ set
$y=[Q_0(H_0-z)Q_0]^{-1}Q_0H_0v$.
Conjugate the inverse's denominator by $a^f$ with $a=11/10$ and $f$ the product hop distance from $S$ capped at $d$. The Hermitian part loses at most $12((a+a^{-1})/2-1)$ by the row bound and $|\Delta f|\le1$. It remains above 0.015. The input has norm at most 12 and distance at most one. Thus the norm of $y$ on the defect columns is at most $(12/0.015)a^{1-d}$. Now
$$
 (H-z)J(v-y)=JK_0v+L(v-y).
$$
Apply $P-PHQ[Q(H-z)Q]^{-1}Q$ on the left. It removes the $Q$ component of the input to $H-z$ and leaves $JK_0v$ unchanged. Its norm is at most $1+12/0.07$, proving the estimate. [Lean](Channel.lean) checks the scalar losses and propagation of the estimates. The operator argument is given here.

For $r=2$ and $R=768,1024,2048$ the bounds are respectively $6.80\,10^{-10},3.42\,10^{-15},2.20\,10^{-36}$ rounded up. For a diagonal element on identical translated inputs the independent term cancels between adjacent ranges. Add the two error bounds to bound that difference. These are bounds on stationary channel coefficients at the same energy. We have retained ordinary translation and possible scattering as dynamical channels, so the estimate does not bound the energy of a merged ground configuration or the complete on-shell scattering amplitude.

## Release on the actual lowest band

The following comparison uses **the full evolution without a wall**, with no spectral assumption on the pair. It checks whether repeated propagation in the retained channels could mimic a force before the bodies meet.

First the internal diameter of the [lowest band](../NOTE.md#isolation-of-a-moving-band-on-the-full-graph) has an exponential tail. Near zero let $E(p)\le51.399$ and take a normalized fibre eigenvector $\psi(p)$. With $w=a^{(D-18)_+}$ capped at any height, use $w-1$ as multiplier in the eigenvalue equation. Writing $u=\|(w-1)\psi\|$ gives
$$
 (51.481-51.399)u^2\le 6((a+a^{-1})/2-1)\|w\psi\|^2 .
$$
Indeed the quadratic form on $(w-1)\psi$ after subtracting the eigenvalue equation has hopping terms bounded by $|H_{ij}\psi_i\psi_j|(w_i-w_j)^2/2$ summed over ordered pairs. Use $w_i/w_j\in[1/a,a]$ and the row bound. Thus $u\le (3/5)\|w\psi\|$ and $\|w\psi\|\le1+u\le5/2$ uniformly after removing the cap.

Use the cell of the lower as the Bloch origin. Its increments are bounded, and this convention is unitarily equivalent in each fibre to the centroid convention. The isolated simple line admits a smooth normalized vector near zero there. By reality $\nabla E(0)=0$. Set $\ell=R^{3/4}$ and choose a smooth compactly supported momentum envelope $\ell F(\ell p)$ in two dimensions, normalized with the Fourier measure. Use a real even profile and the conjugate-symmetric gauge for a rest preparation. Translate one copy by $R$ pitches. For $|t|\le T\ell^2$ with $T$ fixed, the norm outside $|i-i_{\rm anchor}|<R/8$ for the lower is $O_k((\ell/R)^k)$ for **every** integer $k$. By Parseval it suffices to differentiate the envelope times $\psi(p)e^{-it(E(p)-e)}$ in the first momentum coordinate $k$ times. Each first derivative of the exponent costs $O_T(\ell)$ because $\nabla E=O(1/\ell)$, and each higher derivative costs $O_T(\ell^2)$. The same estimate holds in the second cell coordinate. The vector derivatives are bounded on a fixed small compact neighbourhood. The numerical constants here depend on band regularity. No finite packet size is inferred from the exterior gap.

Together with the diameter bound, the independent product $u_t=e^{-itH_0}u_0$ has norm at most $\eta_R=O_N(R^{-N})$ outside the safe interior of $J$, uniformly through this interval, for every $N$. Indeed it suffices to have both lowers within $R/8$ and both diameters below $R/8$. Prepare $Ju_0/\|Ju_0\|$ jointly. Integrating the evolution difference gives
$$
 \left\| e^{-itH}Ju_0/\|Ju_0\|-Ju_t \right\|
 \le \eta_R+24|t|\eta_R .
$$
For the probability of any set of terminal landings the absolute difference is at most $(3+48|t|)\eta_R$ for large $R$. The vector difference costs twice its norm, and the omitted independent outcomes have weight at most $\eta_R^2$. This also bounds the change in the probability that the separation shrinks by a specified fraction, counting failed identifications separately. These statements assume preparation of the band packet. A norm error $\epsilon$ in the joint preparation adds at most $2\epsilon$ to a probability error at any exposure, with the analogous term for the reference. No preparation mechanism or statistical resolution for this limit is assumed proven.

In particular all bounded terminal comparisons, including failure counts and the separation divided by $R$ clipped to a fixed interval, agree with independent releases to every algebraic order for the stated preparations. Packet widths are $o(R)$ and the isolated centroid mobility is positive. A nonzero ordinary inverse-square pull in these pitch and exposure units would instead give relative acceleration $-2C/R^2$ at rest, and a fractional contraction $CT^2+O(T^4)$ by $t=TR^{3/2}$ for small fixed $T$. This rules out that prediction for these carriers on this hand. It leaves close-range exchange, incoming scattering packets, longer observation windows and other choices of field dynamics open.

### Replay from RER

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.recoil.pair
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/dispersion/recoil/pair
python3 -B -W error -m "$m.locality" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
f="$PWD/$d/Channel.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
