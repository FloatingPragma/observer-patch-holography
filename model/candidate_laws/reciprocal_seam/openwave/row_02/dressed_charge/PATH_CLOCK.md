# Can the first charged return predict the next two?

Observer **1557806148** launches a weak lower of charge $-e$ and records whether the same address holds it at the end of one, two or three comparisons. Each duration uses a fresh preparation. The first return fixes an exchange inertia of **1** on the calibrated branch. Fitting the second return as a flight with the field parked gives **1.00229622**. With the three face modes active, a single exchange gain predicts both returns. Replacing the field after each comparison preserves both predictions and changes the third. These are calculated detector probabilities. The Collider replay supplies the sharp writes and enrollment. It contains no acquisition of this coherent flight. [Calculation](path_clock.py) · [All addresses](path_clock.json) · [Independent field calculation](test_path_clock.py)

| Return at 1557806148 | Printed gain | Half charged gain |
| --- | ---: | ---: |
| One comparison | 0.94559002 | 0.98618326 |
| Two, field parked | 0.79555245 | 0.94559002 |
| Two, field active | 0.79641045 | 0.94583064 |
| Three, field replaced between comparisons | 0.58832151 | 0.88164034 |
| Three, field retained | 0.58921310 | 0.88192822 |

## The participating readers

Use the [six-address booking](../electron_weighing/free_scale/README.md) at the rank-49 address 1557806150 and 1557806151 of `20261203-electric-seams-v1/level202-r7904`. The run manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. All four heralds have probability $1/4$. The conditional exchanges deliver the same charged lower to the launcher, leave the neutral upper at 1557806150 and preserve the three colour references. Each herald's joint probability with a final address is one quarter of the corresponding entry in the receipt. The path in order is 1557806168, 1557806192, **1557806148**, 1557806856, 1557806904, 1557806884. Each owner reads whether it holds the lower. The owners compare the unique occupied address and their common count of committed comparisons. They keep the intervening positions unread.

The [sharp balanced words](../electron_weighing/free_scale/words.json) fix the outward electric shifts on all five path links. On signal copies, prepare the field with the [c5 vacuum](../../../SPEC.md#declared-construction) covariance on the three registered hexagons and with mean electric word $F_A$ of the balanced launch at $A$. Set the mean magnetic field to zero. This displaced preparation is supplied. In particular $F_A$ has nonzero curl on the two side faces. A displacement changes the mean without making sharp electric and magnetic measurements compatible.

Each comparison commissions a material exposure $\tau=1/3$ followed by one c4 step with $h=1/3$, $\kappa=18$ and the printed electric factor with zero extra linear term. There is one record per comparison for each participating reader. Matched replicas use the neutral dimer on each path link. Its swap probability $\sin^2(\tau/2)=0.02752153$ calibrates the exposure on the first rising branch. The calendar tying this exposure to a field step is a choice. Keep the six contrast costs active, so two unequal neighbours contribute the same total at every position. Expose the odd exchange projectors only on the five path links. The changed law halves the gain for both directions of charged lower and vacancy exchange, keeping the alphabet, routing, charge writes and neutral reference fixed.

For a separate first-record check, **1557806857 and 1557806859** compare opposite electric readings on their own seam. The first owner's mean in thirds of $e$ is $-1/6$ for each of the first three final addresses and $+1/6$ for each of the other three. Its positive sign probabilities are 0.46705736 and 0.53294264 respectively. For final address $x$ the mean on all seams is $(I-h^2 CC^\mathsf T)F_x$, with $C$ the oriented face boundary and $F_x$ the sharp word transported from $A$. The local variance 4.06454385 comes from the same vacuum covariance as the arrival test. The opposite sign follows from the seam orientation. This conditional comparison detects the field response even when the first address probabilities agree with a parked field.

## How to distinguish kinetic response from a change of energy zero

On the open path the field shift for any sequence of exchanges depends only on the endpoints. Express each charged alternative relative to its own $F_x$. Material motion then uses
$K=\exp(-i\tau J L/2)$ with $L$ the six-vertex path Laplacian and $J$ the charged gain in neutral dimer units. At the first read the address probabilities are $|K_{xA}|^2$. For $s=J\tau$ between zero and $\pi/2$ the return $P(s)$ decreases strictly. Its spectral expansion is a positive sum of cosines of gap times $s$, with every nonzero gap of $L/2$ below two and at least one such gap visible at $A$. Thus this branch fixes $1/J$ in units of action times the neutral inverse rate per squared receiver spacing. For half gain it gives **2**.

A constant gain with parked field predicts $P(2s)$ at the second comparison. No gain on that branch gives both active-field readings. The test tolerates finite counts. Since $|\sin(2a)|\le 2|\sin(a)|$, the spectral sum gives $|dP(2s)/ds|\le4|P'(s)|$. Any parked prediction within $\epsilon$ of the first printed probability therefore misses the second by at least $0.00085800-4\epsilon$. For example, with $2^{29}$ independent copies at each duration the three empirical return proportions are simultaneously within $0.00008$ of their laws with probability above 99% by Hoeffding and a union bound. On this event the three intervals of that radius around the counts exclude a common parked gain and also the printed reset prediction at the third duration. This is a sample size calculation assuming the registered preparation and equal exposures.

Adding an arbitrary rest term $r$ per lower to each material exposure multiplies every history of the same duration by $\exp(-i r\tau)$ per comparison. The field meter, herald and address probabilities are invariant. The path ends and the fixed supports break translation symmetry. Neither a conserved material momentum nor an independently matched limiting speed is established here. An absolute electron mass would require a species identification and a comparison sensitive to the energy above the chosen vacuum.

## Full field calculation

The eigenvectors $u_j$ of $C^\mathsf TC$ give orthonormal electric axes $v_j=C u_j/\sqrt{\lambda_j}$. Write $X_j=v_j^\mathsf T E$, $Y_j=u_j^\mathsf T B$. Their bracket is $\kappa\sqrt{\lambda_j}$ in the commutator convention with the factor $i$ removed. The c4 step has
$\theta_j=2\arcsin(h\sqrt{\lambda_j}/2)$ and $\Omega_j=\sin(\theta_j)/h$. Completing the square in the conserved quadratic gives
$(X_j-h\sqrt{\lambda_j}Y_j/2)^2+(\Omega_j Y_j/\sqrt{\lambda_j})^2$.
The two squared quadratures have vacuum variance $\kappa\Omega_j/2$ each and zero symmetrized cross covariance. This gives
$\operatorname{Var}(X_j)=\kappa\lambda_j/(2\Omega_j)$ and the side seam variance by projection.

In these oscillator coordinates define real displacements
$a_{xj}=v_j^\mathsf T F_x/\sqrt{2\kappa\Omega_j}$.
Let $\ell_x$ be the squared norm of the component of $F_x$ orthogonal to the three axes, divided by $2\kappa$. In the frame of the charged alternative $x$ a field step acts by
$R_x=\exp(-ih\ell_x)D(-a_x)R D(a_x)$.
Here $D$ is a Weyl displacement and $R$ rotates each coherent amplitude by $\exp(-i\theta_j)$. The electric term on the orthogonal component and the Weyl composition phases both enter the comparison. With initial vacuum in this frame, the three-record probability at $z$ is

$$
\left\|\sum_{x,y} K_{zy}K_{yx}K_{xA}\,R_y R_x|0\rangle\right\|^2 .
$$

The final field step preserves this norm. All oscillator occupations are included through coherent overlaps. For the reset control, discard the field in this frame after each intervening step and supply an independent vacuum. This controller includes the conditional removal and restoration of the displacement. It preserves the reduced charged coherences in this frame. For two records the field overlaps are $G_{ab}=\langle0|R_a^\dagger R_b|0\rangle$ in both experiments. At three records the reset control uses $G\otimes G$. Retaining the field instead gives $\langle0|R_a^\dagger R_b^\dagger R_y R_x|0\rangle$. The [independent check](test_path_clock.py) derives all 1,296 complex entries using the raw seam and face update, its invariant quadratic and ordered commutators. With only the central face active the two-record overlap reduces to $\exp[-(a-b)^2/(72\sqrt5)]$ for path indices $a,b$. The side faces change that prediction.

## Reproduction

Run at repository root with the archived Collider version `1fe8ebffd533269d62452c7ec92f0a6fc13eb150` for the sharp comparison.

~~~sh
node model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/free_scale/words.mjs --collider PATH_TO_COLLIDER --verify
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.path_clock" --verify
python -B -m unittest "$pkg.test_path_clock"
~~~

The Collider kernel at `9d8143583b5748c2acca5dfbf967dfc91ce5c706` differs in binary hash. Both revisions give SHA-256 `5a6cb30a10e296bc8a6859ee87aca7d466b5140d06f5f4871dec659f4d286053` for the seven charges and all 49 ordered input columns of both relevant operations. This equivalence covers the material columns used here. To check both copies, pass the two checkout paths.

~~~sh
node --input-type=module - PATH_TO_ARCHIVED PATH_TO_COMPARISON <<'JS'
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
import {pathToFileURL} from "node:url";
for(const path of process.argv.slice(2)){
  const base=path+"/docs/LSS/";
  const {materialTerms}=await import(pathToFileURL(base+"electric-field.js"));
  const kernel=(await WebAssembly.instantiate(readFileSync(base+"engine/lss.wasm"))).instance.exports;
  const stock=[0,1,2,3,4,5,6];
  const data=stock.map(i=>[kernel.electric_charge_thirds(i),stock.map(j=>["repair","exchange"].map(op=>materialTerms(kernel,op,i,j)))]);
  console.log(createHash("sha256").update(JSON.stringify(data)).digest("hex"));
}
JS
~~~
