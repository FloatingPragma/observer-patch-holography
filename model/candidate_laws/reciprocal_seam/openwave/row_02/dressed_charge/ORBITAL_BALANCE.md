# Can an ordinary chamber carry a spin reading and a price?

**Two charged lines give the spin probabilities for all twelve bearings.** In a chamber with one neutral upper, the receivers measure increments of **1.2919 to 1.2939** and **2.7062 to 2.7081** neutral exchange units above keeping the lower at its source, after subtracting the bridge work. Both stocks move by ordinary exchange. There is no [conditional marker contact](MARKER_TURN.md). A second, commuting reading turns at the other angular rate. The two turn signs cancel on the complete record.

Taking both stocks back preserves either reading. Even an optimal measurement of the lower alone succeeds about **61%** or **73%** of the time on the two lines. A double sent instead of the lower gives the same frequencies and angular readings. These are measurements of a joint excitation on a replica. The electron identity and the loading cost of the source remain open.

[Observer counters](orbital_balance.py) · [Exact chamber checks](test_orbital_balance.py) · [Exact angles and operator products](test_orbital_algebra.py)

## What the charged delivery preserves

Use the [five A, H, B bookings and ports](STOCK_BALANCE.md#what-changes-between-the-two-alternatives) of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. H keeps the original neutral upper after heralding L at A with probability ½ over both collars. Bring L to the sending port. On fresh copies B has **one additional U**. Park A's internal exchanges, the other bridges, faces and repairs. Supply the coherent route controls, selectors and [neutral exposure calibration](RELEASE.md#source-and-clock). Count the bridge from zero. The [signed AB exchange](../../../electric.py) sends L to B's vacant port $x$ and writes three thirds. Holding at A writes zero. The difference in field price is $F=1/4$. The inverse restores both readings.

Prepare U in B on the four-dimensional space $W_x$ of antipodally even amplitudes summing to zero, with the axis through $x$ empty. For the clock, take the difference of the first two antipodal pairs ordered by the port number of the neighbour of $x$, with amplitudes $+1/2$ and $-1/2$ on the respective pairs. For any vector in this space the neighbours of a port include one member of each other axis. Hence the adjacency acts as $-I$ and the ordinary unit exchange price is 3.

Number the 132 placements of L and U by ordered distinct ports. Let $J_x$ insert L at $x$. In B use

$$
K=\frac12\sum_{\text{30 edges}}(I-S_e),\qquad D=2K-10I .
$$

Here $S_e$ just permutes the ports of the entire word. There is no electric write inside a cell. On a delivered copy select three commuting properties before any wait.

1. The spatial word is symmetric under interchanging the two occupied positions.
2. Inverting every port through the centre gives even parity.
3. The sixty proper port permutations act in the four-dimensional rotation representation.

The first comparison exchanges the L and U positions. On this two-stock domain it can be read by coherently comparing each occupied pair with its swapped copy, leaving no position record. The second uses the antipodal permutation. For the third the central projector is $\sum_g \chi(g)U_g/15$, with $\chi=4,0,1,-1$ at orders $1,2,3,5$. This is a supplied coherent group measurement with an irrep flag. None of these selectors reads an energy or sets a phase on a hopping link.

For the product projector $P$ the integer checks on $60P$ give

$$
\operatorname{tr} P=8,\quad [D,P]=0,\quad D^2P=2P,\quad
\operatorname{tr}(PU_g)=2\chi(g),\quad\operatorname{tr}(DPU_g)=0 .
$$

Thus $P_\pm=(P\pm DP/\sqrt2)/2$ each carry one copy of this representation at $5\pm1/\sqrt2$. At **every** $x$, on the entire four-dimensional input,

$$
 J_x^\dagger P J_x=J_x^\dagger DP J_x=I/12,\qquad
 J_x^\dagger P_\pm J_x=(1\pm1/\sqrt2)I/24 .
$$

These are compressions to $W_x$. In particular, selection succeeds with probability $1/12$ for every input and preserves inner products after normalization, even in the presence of a retained reference. The two outcomes separately preserve the same information. A uniform U on the other eleven ports gives zero accepted weight. The selectors and the preparation matter.

## Weigh both lines without selecting a frequency

A and B compare holding with sending. Use the same input on both alternatives and the common selector $P$ on delivery. Attenuate the held amplitude by $1/\sqrt{12}$ so each path passes with probability $1/12$. Keep the successful flag without copying the path. On B's clock wait $t$ neutral exposures with B's internal contacts at gain $g$. Apply the inverse AB exchange on the delivered alternative and read the control in four phases. Retain all outcomes, including failure to return L. Matching the held word requires L at $x$. The contrast at zero delay is $1/\sqrt{12}$. Multiplying the complex reading by $\sqrt{12}$ gives

$$
 M_t=e^{it(F-3g)}\sqrt{12}\langle e^{-itgK}\sqrt{12}PJ_x u\,|\,J_x u\rangle
 =\sum_{\pm}\frac{1\pm1/\sqrt2}{2}\exp[it(F+g(2\pm1/\sqrt2))] .
$$

The simulation evolves the full matrix on the left. The decoder uses only the measured quadratures, the field price and a bound on the spectrum. With phases $c\pm d$ and both weights nonzero, $M_t^2-M_{2t}$ is a positive multiple of $e^{2ict}$ unless the two phases coincide. Its argument fixes the centre modulo $\pi/t$. At most ten incident swaps change any word, so $0\le K\le10I$. With $0<g\le1$ both corrected frequencies lie in $[-3,7]$. The quarter and half waits fix the branch of $c$. The rotated real part at a quarter wait exceeds $\cos(\pi/4)$ with uncertainty, certifying $d<\pi$ since $d\le5$. Waits one and two refine $c$ and give $d=\arccos\operatorname{Re}(M_1e^{-ic})$. Remove $F$ once from each frequency. The decoder receives neither $g$ nor a target mass.

The held-out wait uses $z=M_1^2-M_2$, $q=z/|z|$ and predicts $M_3=M_1M_2+q(\overline M_1M_2-M_1)$. Across the five bookings and both gains the measured residual stays below 0.000063. Halving the exchange rate with the same clock gives 0.6413 to 0.6514 and 1.3486 to 1.3584. The electric price stays fixed.

## Which observer keeps the orientation?

For the positive 72° port permutation $R_x$ around a registered axis form the five Fourier outcomes

$$
 F_{xk}=\frac15\sum_{j=0}^4 e^{-2\pi ijk/5}R_x^j .
$$

Read the slow sign $S_x$ as plus on 1,3 and minus on 2,4. The fast sign $T_x$ is plus on 1,2 and minus on 3,4. Coherently copy just the requested sign, erasing the individual bin. Bin zero is absent on both lines. On controls outside this support count zero as minus.

The [operator check](test_orbital_algebra.py) uses the Gram matrix $\chi(g^{-1}h)$ of the sixty permutations in this representation. It multiplies the Fourier coefficients as integers modulo the fifth cyclotomic polynomial. Each residual below is a linear combination of group matrices orthogonal to every group matrix, hence vanishes. For the normalized registered slow and fast bearings $r_x,b_x$,

$$
 \{S_x,S_y\}=2r_x\cdot r_y\,I,\qquad
 \{T_x,T_y\}=2b_x\cdot b_y\,I,\qquad [S_x,T_y]=0 .
$$

A plus at $x$ followed by a plus at $y$ therefore has conditional probability $(1+r_x\cdot r_y)/2$ on the slow reader. The fast reader reverses the order of the two oblique probabilities. Each real input gives the first sign with equal probability since its two conjugate modes have opposite signs. These tests use port permutations. They do not establish that an external spatial rotation must act this way on a free particle.

The three independent components of each sign satisfy the Pauli anticommutators. Each generates a two-dimensional matrix factor here. Indeed the first two orthogonal components anticommute and square to one, so they generate a copy of the two-by-two matrix algebra with multiplicity two. The other reader supplies a commuting copy of the same size, exhausting the commutant. The four Fourier bins give

$$
 R_x=e^{-i\pi S_x/5}e^{3i\pi T_x/5}.
$$

Five steps give minus on each factor and **plus** on the full word. This factorization of the detector records gives no minus for an exchange of two independent charged particles.

At B 1553752667 use the uniform mixture on $W_{10}$. Resolve both stationary lines on separate copies, keeping both flags with the probabilities above. Their inputs are maximally mixed within each selected line. Read either sign, wait one exposure and return the entire word to A 1553752664. The identified correspondence is equal port numbers. For each of the twelve slots bring it to B port 10 and the matching A slot to port 8, exchange and undo the local routes. Park the field step and prices during the pulses. All 132 words restore the AB flux and leave B vacant. A repeats the reader before the signs are compared. All twelve axes give agreement one. Recording both positions at B before sending gives ½. The sign difference on either line is imaginary in the real word basis and its diagonal vanishes.

Now grant the observer every measurement on the position of L alone, discarding the U position. For the two equally likely signs the best success is $1/2+\|\operatorname{tr}_U(\rho_+-\rho_-)\|_1/4$. The positive spectral projector of the difference maximizes the probability advantage. Computing the twelve-position marginal gives 0.607741 and 0.725592 on the lower and higher lines respectively, for either reader. This bound concerns that marginal. A joint decoding operation before separation changes the experiment. Since the two positions are exchange symmetric, the U marginal gives the same answer. Even perfect joint recovery cannot assign the orientation to L alone.

## Counting and controls

Use seed 79044661258 and $2^{30}$ initial trials per gateway to count the H flag and acceptance. The other banks simulate $2^{38}$ **retained** trials per setting. They require separate preparations. At most 4,096 binary means have simultaneous 99% Hoeffding radius $\sqrt{\log(8192/0.01)/(2\cdot2^{38})}+10^{-9}$, including a numerical allowance. The initial trial counts have their own smaller sample size and do not enter these intervals. Allow $2\sqrt{24}$ times that radius per complex reading. For equal disk radius $e$, the radius on $z$ is $(2|M_1|+e+1)e$. Use the tangent angle of that disk at the origin and propagate both ends through the inverse cosine. For the held-out prediction the change in $q$ is bounded by twice the disk radius divided by the observed modulus. The [calculation](orbital_balance.py) includes the held-out reading's own error. The bounds assume ideal selectors, unit correspondence and calibrated timing.

Replacing L by D while retaining the same U gives the identical 132-word matrix and bridge price. The negative load can instead be checked by the [terminal comparison](../catalogue_balance/TERMINAL.md). The measured frequencies compare two placements with equal total inventory. A common energy per load cancels. No conversion to a physical electron energy follows.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.orbital_balance
d=model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge
python -B -m pytest -q "$d/test_orbital_balance.py" "$d/test_orbital_algebra.py"
~~~
