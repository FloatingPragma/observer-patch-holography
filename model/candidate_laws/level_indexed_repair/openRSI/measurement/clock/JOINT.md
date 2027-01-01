# Which records can two qubit descriptions share?

**2a and 2b · One extra bit changes the answer.** On two independent copies of the [three-pair experiment](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/README.md), every exterior comparison allowed below has a two-qubit description. Giving the comparator one additional sign from a private book permits a binary answer that no joint quantum measurement can reproduce while preserving the same local calibration. The exact best worst-case error is **1/16 in probability**. Keeping only the final yes or no, and checking that its frequency is affine in each preparation, does not prevent the failure.

This decides an access question on the measured apparatus. It leaves open how the reference law selects the physically available preparations and detectors. The [four-outcome comparison](BELL.md) shows how classical access can also imitate a valid entangled measurement. The [repeater test](../../relay/README.md) needs independent sources and isolated instruments.

## The public experiment

Use two independently enrolled instructions A and B, drawn from any two mixtures of the six antipodal pole pairs. Use the straight preparation with four equally weighted orientations per split and initial product. The buyers are 1028 on complete Level 4 or 32674306 on either bounded Level 202 mount, on separate copies. On each buyer's **third receipt** multiply the signs by door. Settings 0, 1 and 2 ask for $Z,L,R$. The corresponding unit vectors form a planar trine with mutual inner product $-1/2$. Use subscripts for the two preparations, so $L_A=L\cdot s$ for calibrated vector $s$ and $Z_B=Z\cdot t$ for $t$. The [local calibration](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/PROOF.md) uses ordinary mixtures and identifies all equal antipodal averages.

**Exterior control.** Keep the [completed-source restrictions](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/completed/README.md#why-there-are-only-27-cases) separately on each copy. There is no preparation label, replay of the hidden ticket, access to pre-existing private records or extra signal about a split. Allow the laboratory to interleave the two inquiries and choose each next command using previous exterior answers. Storage, coins and classical communication between the buyers are allowed. Only one write per independent input is used.

The first payment of each facing pair leaves at most its first payer's sign available to subsequent service. Give the laboratory even this sign each time. On either copy the first two queried signs are independent fair bits given the split and initial product, even conditional on the other copy's past. Generate them from coins. When the third query on that copy is specified, the three choices define one straight setting. Draw its product from the calibrated qubit measurement, then multiply by the first two answers to give the third sign. This reproduces the conditional law because the four orientations at fixed parity are equally frequent. Induction works for any interleaving and any finite number of independent copies. Earlier payments, stopping decisions and later reports can all be processed as in the single-copy reduction.

Thus the **entire exterior transcript** is simulable by local qubit measurements and classical communication. Each final effect is a sum of positive product effects. This inference would fail if the two preparations shared an unreported variable, or if seeing both members' earlier private receipts were an allowed operation.

## Supply one private bit

B uses setting 0 with sign $b$. At the first facing pair compare the two members' first private receipts. Let $d$ be $+1$ if their signs agree, $-1$ otherwise. The [book decoder](prepare.py) gives $d=(-1)^{v\mathbin{\&}1}$ for split $v$. On the same ticket $bd$ is the product that setting 1 would have given. Hence $\mathbb E b=Z_B$ and $\mathbb E bd=L_B$.

* If $d=+1$, A asks for R and negates its sign.
* If $d=-1$, A asks for Z or for negated L with equal chances.
* Report **yes** if the resulting sign differs from $b$.

The private comparison and its communication to A are supplied. Let $\lambda$ be the independent fraction of trials using that comparison. In the rest keep B at 0 and use A at 0 without negation. Only the final answer is scored. Put $e=Z+L=-R$ and $f=(Z-L)/\sqrt3$. These are orthonormal. The signed correlation $C=1-2\Pr(\mathrm{yes})$ is

$$
 C=s^\top M t,\qquad
 M=(1-\lambda)ZZ^\top+
 \lambda\left(\tfrac12 ee^\top+\tfrac34 ff^\top\right).
$$

Indeed the two branches contribute $-R_A(Z_B+L_B)/2$ and $(Z_A-L_A)(Z_B-L_B)/4$. The result respects the two local mixture equivalences even with the private bit withheld from the final record.

**At the same setting.** On B, instructions $(v,x)=(7,4),(6,4)$ give the identical entire archived buyer book, `1b1d183c39` at 1028 and `1c1b183d39` at 32674306. But 1563 or 32674421 in the first pair records mask 7 versus 5 on receipt one. The partner pays first on this setting. The two alternatives merge to the same mask for future service. The past entries stay distinct.

More strongly, B at setting 0 has the same histogram of all eight complete buyer books for L+ and R+. Keep A independently at L+. At $\lambda=1$ the private comparison predicts **5/32 versus 5/8**. A device given just those B books and independent access to A must give the same frequency for both. At this fixed B setting its worst error on these two comparisons alone is at least $15/64$. Changing settings is allowed in the next bound.

## Even allowing any two-qubit detector

For each $n=Z,L,R$ take the signed average $D_n$ of $C$ on the four pairs $(\pm n,\pm n)$, weighting by the product of the two signs and dividing by four. This removes any constant and single-lab terms of a competing prediction. Since the three axis projectors sum to $3I_{\rm plane}/2$,

$$
 W=\tfrac23(D_Z+D_L+D_R)=\operatorname{tr}_{\rm plane}M=1+\lambda/4.
$$

For any two-qubit signed observable $O$ between $-I$ and $I$, this witness is the sum of its $ee$ and $ff$ Pauli coefficients. The commuting products $\sigma_e\otimes\sigma_e$ and $\sigma_f\otimes\sigma_f$ have simultaneous Bell eigenvectors with signs $(+,+)$ and $(-,-)$. The other diagonal Pauli product has the same sign on both. The difference of their expectations of $O$, divided by two, is exactly $W$. Hence $|W|\le1$, for either orientation of the local complex coordinates. The test uses only the twelve product preparations. The Bell vectors prove the bound without asking the laboratory to prepare them.

Extra local dimensions do not help **if the same sharp trine, equal antipodal mixtures and product composition are preserved**. On the support of each common average $\Omega$ the [sharpness argument](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/PROOF.md#the-two-trines) gives two anticommuting reflections along $e,f$ commuting with $\Omega$. Identify the positive and negative spaces of the first by the second. In these coordinates the reflections act as two Pauli matrices times identity and $\Omega=I_2/2\otimes\tau$ for a fixed multiplicity density $\tau$. Every trine input has this same extra factor. Averaging a joint detector against the two fixed factors yields a two-qubit detector. Allowing different hidden preparations at the common average abandons precisely this premise.

A uniform error $\eta$ in the yes frequencies changes $W$ by at most $4\eta$. Thus $\eta\ge\lambda/16$. **Attainment** uses no private record. Replace the private branch by a common choice of Z, L or R with weights $5,5,2$ out of 12, ask that setting on both sides and report disagreement. This subtracts $\lambda(ee^\top+ff^\top)/8$ from $M$. Its probability error is at most $\lambda/16$ for all calibrated unit-ball vectors. Equality occurs already on equal trine axes. The sharp bound uses the antipodes and an exact local calibration. Local calibration errors would need a separate allowance.

## Replay and scope

Run `python3 -IBS joint.py`. The [replay](joint.py) uses the original archived books, checks the fixed-setting collisions and tests all 144 ordered pole pairs on each mount with exact counts. Products of censuses represent the independent preparations. Neither a native random source nor a physical link between mounts is assumed to have been observed. The comparison is related to [product-input measurements beyond the ordinary quantum effect set](https://arxiv.org/abs/1903.01658).

The next physical test is a registration that actually delivers the missing first-pair sign to an exterior observer before choosing A. If such delivery is part of the physical domain, one must revisit the preparation equivalence or the composition rule. Restoring an instantaneous mask cannot withdraw a receipt already delivered.
