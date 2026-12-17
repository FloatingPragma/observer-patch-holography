# Two terminal signs admit a proposal from an unnamed station

[Executable reader](blind_gate.py) · [Independent checks](test_blind_gate.py) · [Pilot calibration](panel.py) · [Original observations](receipt.json)

**Result.** A receiver at known $x$ can select the exact order-three proposal with at most **two independent terminal high-bit signs** at a common hidden setting $v$. It accepts a stationary proposal with probability $7/32$, including every rejection. The three standard sign questions alone fail. Two additional finite analyzer programs and random local exchanges suffice. No joint two-copy operation, intensity fit, station name, pilot estimate or clock reading enters the acceptance test.

## 2a · What the receiver gets

Use the eight [registered homes and controls](../scatter/README.md#which-records-are-compared) on v5 Level 202 World fork 204, job 20261216-v5-r13952-02, seed 2026120202 shot 0. [Manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. The archive supplies the opening. All further questions are simulated follow-ups on separate prepared copies. Program visits count operations. They assign no elapsed time.

A supplier draws a pilot from the stationary panel, keeps its replay settings private and answers questions on fresh copies. A later label or activation must belong to that same proposal. The receiving controller gets only two signs, with the analyzer choices and a random ticket of its own. Write
$$
 D(x,v)=3(1+x\cdot v)^2+(1-|x|^2)(1-|v|^2),\qquad K=2D/7 .
$$
The acceptance chance conditional on $v$ is $D/16$. Since $\sum_j\pi_j K(x,v_j)=1$, the conditional law of an accepted proposal is $Q_{xj}=\pi_j K(x,v_j)$. Every proposal and its possible preliminary rejection counts. The stationary sampler and replay of the same hidden setting are supplied. This implements a row of $Q$ without retrieving the name of the admitted station.

**The finite signs.** In the four odd amplitudes treat the two rows as the high bit and the two columns as the low bit. Apply a uniformly chosen low-bit Pauli before the analyzer, using a complete exchange on each row and a double phase on each second column. The average removes low-bit correlations. Apply a fixed word $U$, then read positions 0–3 against 4–7. The output mean is $a\cdot v$ with
$$
 a\cdot\sigma=\tfrac12\operatorname{tr}_{\rm low}
 \big[U^\dagger(Z\otimes I)U\big].
$$
For the empty word and the two lists in WORDS the three vectors, in units of $1/128$, are $(0,0,128),(90,-81,33),(-110,-46,-34)$. The tests verify the Gaussian integer products exactly. High-bit quarter exchanges and phases before the analyzer generate the 24 proper axis permutations with signs. Reversing the terminal bins supplies the remaining signs. The reader checks all 102 resulting questions on all 57 prepared pilots by the full enrolled tree with its electric field. All 57 preparations can use proper rotations since the absolute pilot triples have repeated components. Each sign uses at most 449 analyzer visits after preparation. No partial word is measured.

**The ticket.** For each receiving orbit the ten pairs of detector indices in SUPPORT give a certificate. The orbits are the original four plus $(0,0,12)$ and $(0,8,8)$ in sixteenths, with all signed permutations. For one representative solve the ten coefficient equations
$$
 \sum_{ij}c_{ij}(1+a_i\cdot v)(1+a_j\cdot v)=D(x,v).
$$
A linear feasibility search selected the supports. The reader solves the square systems with exact fractions, verifies every coefficient and checks $c_{ij}>0$. The sum is $4-|x|^2$. Select pair $i,j$ with probability $c_{ij}/4$ and reject on the unused fraction. Rational tickets can use fair bits with retries. Accept a selected pair exactly on two positive signs. The resulting identity holds on the whole hidden unit ball. The compiled receiver library covers 75 receiver settings. Changing the first sign to a fresh independent station moves the accepted distribution by up to .11690 in total variation.

## 2b · All later visits without a relay label

The [centred quadratic and linear modes](FOUR.md) have eigenvalues $1/28$ and $2/7$. The one-step law annihilates the remaining centred modes. Consequently the entire sum after launch, relative to $\pi$, is
$$
 G(x,v)=\sum_{k\ge1}(Q^k_{xv}/\pi_v-1)
       =\tfrac{28}{27}(K-1)+\tfrac{28}{45}x\cdot v.
$$
The positive law $1+(27/56)G$ is an equal mixture of $K$ and $1+(3/5)x\cdot v$. For the latter choose coordinate $i$ with probability $3|x_i|/5$, test one sign oriented by $x_i$, and use a fair answer on the leftover probability. The largest coordinate sum is $21/16$. Keep positives with probability $7/16$ for the same $7/32$ admission. This realizes a positive average whose difference from the stationary sample gives the Green comparison. The distinction between this difference of frequencies and a positive transition matters. The code checks the complete Green identity against the independently inverted finite walk.

**A measured comparison.** Randomizing the receiver between $x$ and $-x$ removes the dipole. The [normalized even reader](REGION.md) then needs $168(K_{\rm even}-1)$ since $(24/(4/27))(28/27)=168$. The replay gives each archived second-bank activation of the reversed XY filter 32 independent ticket attempts on new pilot copies, at most 64 signs per activation per position. These counts come from the simulated follow-up bank. The supplier stratifies by preparation to replay existing counts and combine with stationary weights. The controller's decision for a single trial uses only the two signs and ticket. The simulation samples settings, first signs and second signs separately by their aggregate multinomial and binomial laws, seed 202612171437.

| Input | Centre | Opposite pair about $(1/2,1/2,0)$ |
|---|---:|---:|
| Ray | $1.38986\pm.16246$ | $-1.56159\pm.14938$ |
| Mixture | $.65167\pm.16246$ | $.63468\pm.14938$ |

For $p=7/32$, let $g_i$ be the even admission probability, $M=32$ and $A_i$ the admitted count for one activation. Multiply its signed difference by $A_i/(Mp)-1$. The conditional second moment of that multiplier is $(g_i/p-1)^2+g_i(1-g_i)/(Mp^2)$. The [Bernstein check](experiment.py) uses this factor on each variance and $1/p-1$ on the absolute bound. Union exception is at most $8e^{-26}$ for four fixed comparisons. The widths include repeated tickets sharing the same original activation. They exclude calibration errors. The sign change concerns a supplied effective response. An independently moving physical ruler remains a separate premise.

## Why the operations matter

* **One affine sign** gives an affine acceptance probability. The target has a nonzero quadratic part. The 57 settings determine all quadratics, so two are necessary in this class.
* **Only standard X,Y,Z signs** allow no two-query positive rule at any of the 56 noncentral receivers, even adaptively. The acceptance polynomial must stay nonnegative on the whole coordinate cube, where those three coin laws are valid. Agreement at the 57 nodes forces polynomial equality. At the cube corner opposite $x$, $D=3(1-\|x\|_1)^2-2(1-|x|^2)<0$ on every noncentral orbit in SUPPORT. At zero the decomposition $D=1+\sum_i(1-v_i^2)$ works.
* **Both labels hidden.** Even arbitrary affine single-copy signs with at most two independent queries at each end cannot implement the row by positive thinning on this panel. The acceptance polynomial has degree at most two separately in $x,v$. It must equal $c(x)K(x,v)$ for an unknown row success rate $c$, also at most quadratic by averaging over $v$. The 57 points determine cubics by an exact rank-20 test. Comparing the linear coefficient in $v_1$ forces $c(x)x_1$ to be quadratic, hence $c$ affine. Comparing the mixed coefficient of $v_1v_2$ forces $c$ constant. Equality therefore extends to both whole balls. At $v=-x$ on the unit sphere $K=0$. Every nonzero accepted transcript is a product of nonnegative affine probabilities, strictly positive for almost every such $x$. Integrating over the sphere gives the contradiction, including mixtures of adaptive policies. This exclusion needs independent copies and no additional information about the labels.

## Other receivers and a joint comparator

For known $x=r e$ let $u=e\cdot v$, choose two orthonormal transverse directions $f_1,f_2$, and put $a=(5r-1)/(5-r)$. The following positive product formula works with ideal arbitrary axes.
$$
 D=\tfrac{5(1+r)^2}{12}(1+u)^2
   +\tfrac32(1-r^2)(1-u)(1+u)
   +\tfrac{(5-r)^2}{24}\sum_{j=1}^2
   \left[(1+au)^2-(1-a^2)(f_j\cdot v)^2\right].
$$
Each bracket uses the two unit axes $ae\pm\sqrt{1-a^2}f_j$. There is also a finite existence argument for every fixed interior receiver. Set aside a sufficiently small positive constant $\epsilon$. Use weight $H=(5+r^2-\epsilon)/2$ on the transverse brackets with random axial component of mean $3r/H$ and second moment $1-2(1-r^2)/H$, and the remaining weight $4-r^2-\epsilon-H$ on $1-u^2$. At zero reserve the component variance is $5(1-r^2)^2/(5+r^2)^2>0$, the second moment is below one and all weights are positive. These inequalities persist at small reserve, so a finite mixture on $[-1,1]$ exists. The coordinate products uniformly averaged over both axes and senses give one and span the ten coefficients. Their positive reserve can absorb any sufficiently small coefficient error. Approximate the desired axes by [finite four-rail words](../scatter/README.md#why-these-choices-determine-the-radius-law) followed by low-bit averaging in the Heisenberg picture. Adjust the reserve to correct the residual exactly. This gives existence with calibrated mixing probabilities. The explicit rational certificates above avoid a limiting instrument on the tested orbits.

**Supplied joint alternative.** For two copies of the reduced high-bit density matrix $\rho_v=(I+v\cdot\sigma)/2$, the effect
$$
 E=\left[3(I+x\cdot\sigma)^{\otimes 2}
         +4(1-|x|^2)P_{\rm singlet}\right]/16
$$
has expectation $D/16$ because the singlet probability is $(1-|v|^2)/4$. The triplet eigenvalues before division are $3(1\pm r)^2,3(1-r^2)$ and the singlet value is $7(1-r^2)$. This would require a supplied joint measurement. The registered calculation uses separate terminal records.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -W error -m "$m.blind_gate"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_blind_gate"
~~~
