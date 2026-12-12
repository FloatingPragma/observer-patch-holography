# Does slow exchange select the inward launch?

**The lowest mode of the isolated resonant component gives an outward response on the red marker.** Two other stationary preparations give opposite signs at matched recoil and the same distribution of projected energies. This test uses the [existing two-station release](../NOTE.md) with new openings. It addresses selection by a slow isolated preparation. The source drive and terminal release still use the original clocks.

## Which alternatives survive one field step between weak contacts?

The four original words are not closed. For example, lower–blue–red–lower can exchange the last pair, moving red outside at unchanged field price. The colour at the second site can also exchange with its green neighbour. Keeping all contacts gives **90 words**. In the [site numbering](../kinetic.py), the two variable lowers occupy $ac,ad,bd$ in positions $0,1,2,3$ named $a,b,c,d$. Among the six colour positions in $0,1,2,3,7,8,11,12$ choose any distinct red and blue locations. Every choice occurs. The rest of the inventory stays fixed.

[The enumeration](price.py) uses the [electrical identities](../PROOF.md) for the regular plane. The two recurrences $LE=\delta_0$ and $TE=0$ on symmetry classes of triangular steps through radius 11 determine the needed entries through radius 12 with $E_{00}=0$ and $E_{11}=1/3-\sqrt3/\pi$. To check the latter identity in the normalized Fourier integral put $k_1=t+u,k_2=t-u$, a uniform covering of the torus. Averaging $-\sin^2 t/[2(2-\cos^2u-\cos u\cos t)]$ in $t$ gives
$$
 E_{11}=-\frac1\pi\int_0^{\pi/2}
 (2-\cos^2u-\sin u\sqrt{4-\cos^2u})\sec^2u\,du
 =\frac12-\frac1\pi\int_0^1\frac{5-2x^2}{\sqrt{4-x^2}}\,dx .
$$
The second equality integrates by parts with $x=\cos u$. Substitution $x=2\sin v$ gives the stated value. All charges therefore have prices affine in $\sqrt3/\pi$ with rational coefficients. [Rational bounds](test_band.py) put all 96 departing charge-sector/contact combinations strictly between $1/8000$ and one in absolute phase. Some decrease the phase by more than 0.004. This component need not minimize the static field price.

Take the infinite regular plane first, with the c4 linear term zero. In the [weak-contact limit](../../../../band_drift/LIMIT.md) consider only initial vacuum-dressed words of this component. After removing their common phase the field step $D$ fixes their injection $J$. A nonempty photon sector has no atom at that phase. Indeed its independent momentum labels have Lebesgue measure class, and for fixed other labels the first mode angle would have to take a prescribed value modulo a turn. Its nonconstant analytic triangular symbol takes each such value on a null set. The vacuum on each departure has different phase. Consequently for $A=HJ-JB$, $B=J^*HJ$, the Cesàro means of $D^j A$ tend to zero in norm by the spectral theorem on each of the 90 columns. A shift of the starting index preserves this norm. The exchange generator $H$ is bounded since at most 48 contacts can act on the sixteen non-background singles in any word. Each dressed hop is unitary on its electric records.

Split $N$ exposures of size $t/N$ into blocks of $m$ steps with $m\to\infty$ and $m/N\to0$. Comparing a block on $J$ to $J\exp(-itmB/N)$ leaves the first-order error bounded by $|t|m/N$ times that Cesàro norm and a remainder $O((m/N)^2)$ by boundedness. Telescoping over blocks proves convergence on these inputs for fixed $t$. A last partial block costs $O(m/N)$. This argument gives no finite waiting-time tolerance or interchange with the fixed-sphere limit. A remote partner generally splits the degeneracy. This is an isolated preparation test.

## The marker reading

[The calculation](read.py) projects every incident contact. A swap between different labels contributes $1/2$ on the diagonal, and a retained hop contributes $-1/2$ times one for equal charges or the one-hop visibility $F$ for a four-unit write. On the three normalized uniform sums in sector order $ac,ad,bd$ the diagonal is $(17,16,17)$ with adjacent entries $-F/2$. Its positive lowest vector $(a,c,a)$ is the unique component ground by connectedness and nonpositive off-diagonals. Its energy is $16.5-\sqrt{1/4+F^2/2}$ and $ac=F/(2\sqrt{1+2F^2})$.

Use the same isolated preparation at A and B. Measure the work $W(k)$ after a phase kick $k$ times red's axial coordinate $Y$. All nonzero hop lengths along this axis are $1/2$, so for these real preparations $W(k)=W(0)+4\mu(1-\cos(k/2))$ with mobility $\mu=W''(0)$. At B the actual terminal generator is the full $H$. The code sums the two paths to every common terminal word, **including departures**, weighted by $2Y_{\rm end}-Y_i-Y_j$. Only the near and far four-unit writes respond. Zero-write terms connect the same charges and do not respond. The resulting weights are $u,-u$ for the settings here. The source factor $s$ on each bond is minus twice the sum of real opening coherences over pairs it exchanges, counted once. Thus the inward slope is $su(L_1-L_0)$ in the [existing normalization](../NOTE.md). On the uniform ground the two path matrices give $u=ac/12$, while $s=-2ac$. The product is $-F^2/[24(1+2F^2)]<0$.

## A stationary control with the same energy distribution

The 18-dimensional space recording the charge sector and red address, uniform over five blue locations, is invariant because all colours hop identically. Call this normalized embedding $R$, and its blue counterpart $P$. Take the second and tenth eigenvectors $v_i$ of the 18-dimensional restriction ordered by increasing energy. They have zero address sum in each sector by orthogonality to the uniform modes. For each, $r_i=Rv_i$ and $q_i=(5P v_i+Rv_i)/\sqrt{24}$ are orthonormal eigenvectors at the same energy. Summing over the five allowed partners gives $R^*P v_i=-v_i/5$. The two embeddings also give the same charge probabilities and source coefficient. This follows sector by sector since each allowed source hop transports all colours by a bijection. It need not preserve the red address.

Choose each energy with probability one half. A first preparation uses $r_2,q_{10}$. In the second, replace $r_2$ by $q_2$ with probability 0.3913495 and $q_{10}$ by $r_{10}$ with probability 0.7893872. The [replay](read.py) solves the two linear equations matching $\mu$ and reversing $u$. These choices follow inspection of the modes. All four separate mobilities are positive.

| Preparation | Mean work | Red inertia | Source $s$ | Receiver $u$ | Direction |
| --- | ---: | ---: | ---: | ---: | --- |
| Lowest isolated mode | 15.656618 | 7.17836 | −0.569442 | +0.023727 | Outward |
| First stationary mixture | 16.554266 | 10.63102 | −0.144076 | −0.004819 | Inward |
| Second stationary mixture | 16.554266 | 10.63102 | −0.144076 | +0.004819 | Outward |

[Predicted readings](readings.json) use the fine regulator $F=0.9605141776$ and both windows of the [source calculation](../readings.json). The stationary mixture comparison is numerical. The work distribution quoted is for the isolated projected Hamiltonian at zero kick. The red address distributions can differ. No bound moving mass, thermal selection, or common proper acceleration follows from these experiments.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.shield.band
python3 -B -m "$p.read"
python3 -B -m pytest -q -p no:cacheprovider -W error "${p//.//}"
~~~
