# Does the same pair respond differently to different incident frequencies?

**Yes per initial local field. Per accumulated local phase the response is constant.** The frequency dependence comes from the eleven readings that the apparatus lets accumulate before the echo. This test finds no further frequency dependence of the contact.

[Design](INCIDENT_DESIGN.md) · [Receiver records](incident.json) · [Acquisition and tests](incident.py) · [Sphere, assumptions and phase calibration](README.md)

## One contact and 26 independently measured incoming tones

Fix A, M and B at observers 1, 10 and 25. Keep the same three strict writes, the echo at M after eleven local records and the two B questions after eleven more. No controller learns A. On fresh copies add either sign of each of the 26 calibrated transverse electric waves to the initial Gaussian, with initial magnetic offset zero. These are commissioned coherent inputs on the declared oscillator lift. They preserve divergence. The matched free wave records give phase advances $\phi$ from 0.366007 to 1.008749 radians per comparison and spatial wave numbers from 1.091901 to 2.899559 in the adopted chart. Each frequency comes from three successive free readings in [modes.json](modes.json). The two scales covary in this family.

On wave-only copies measure the local seam fields $e_M(n),e_B(n)$. The isolated first phase gives $g=2\Theta_M(1)/3$. Write

$$X=g\sum_{n=0}^{10} e_M(n),\qquad Y=g\sum_{n=0}^{21} e_B(n).$$

The displacement amplitude is $\lambda$, with both signs of unit amplitude tested. The free step gives $e(1)=(2\cos\phi-1)e(0)$ and $e(n+2)=2\cos\phi\,e(n+1)-e(n)$. Thus $e(n)/e(0)=\cos((n+1/2)\phi)/\cos(\phi/2)$ and

$$\frac{X}{e_M(0)}=g\frac{\sin(11\phi)}{\sin\phi}.$$

The signed sum changes sign with frequency. Its zeros move when the echo is rescheduled.

## Exact small-signal prediction

For one free step with fixed charge words the [dressed propagator](measure.py) $V_d$ is a scalar times $W(-\alpha_d) R W(\alpha_d)$ for the total word displacement $d$. On a coherent input $W(u)|v\rangle=e^{i\operatorname{Im}(v^\dagger u)}|v+u\rangle$. Write $R v$ for the free rotation. Commuting the incident displacement through that step gives

$$V_d W(v) = e^{2i\operatorname{Im}[v^\dagger(1-R^\dagger)\alpha_d]} W(Rv) V_d.$$

On each line with $R=e^{-i\phi}$, squared frequency $w$ and $\Omega=\sin\phi/h$, the [kick formula](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/pair_field/NOTES.md) gives $(1-R^\dagger)\alpha_d=-ih c_d/\sqrt{2\kappa\Omega}$, where $c_d$ projects the seam kick into that oscillator. Summing the exponent over lines yields $-ih d^\top e/\kappa$, since the free electric reading satisfies $d^\top e=\sum c_d\sqrt{2\kappa/\Omega}\operatorname{Re}v$. The incident displacement commutes with the word-only echo in this dressed basis. Its final common translation cancels in every overlap. In the bra-minus-ket word difference each extra moved word contributes $g\lambda e(n)$ radians on its own seam. Summing gives $(n'-m')\lambda X$ for pre-contact M words $n',m'$ because the output words must agree. The B contrast adds $\lambda Y$. This derivation holds for any coherent input on the stated lift.

The echo's moved projector is $(I-\sigma_x)/4$ on the two input words. Conditional on either A word $a$, its diagonal contributes $1/4$ and its off-diagonal term has just the two harmonics $e^{\pm i\lambda X}$. Hence the moved probability and its derivative are

$$p_a(\lambda)=\frac{1-(1-4p_a(0))\cos(\lambda X)}4+\Pi_a\sin(\lambda X),\qquad p_a'(0)=\Pi_a X.$$

From the lowest frequency alone measure $\Pi_a=[p_a(+1)-p_a(-1)]/(2\sin X)$. Use the original zero-wave probability for each A word. The B forecast uses only the previous A0 three-setting calibration $C,P,Q$ and the two independently measured sharp A phases $X_A,Y_A$,

$$z_a(\lambda)=e^{i(aY_A+\lambda Y)}[C+P\cos(aX_A+\lambda X)+Q\sin(aX_A+\lambda X)].$$

After removing the prefactor the derivative per unit X is $-P\sin(aX_A)+Q\cos(aX_A)$ at every frequency. A stored pre-contact M word eliminates the off-diagonal terms. Only the direct factor $e^{i\lambda Y}$ remains in the change of the marked B signal.

## Checks against direct propagation

The acquisition propagates each coherent input through both intervals and sums the echo branches before reading B. Separate trials at M retain blank, kept and moved results. Neither calculation uses the predicted phase shifts. The decoder uses only the two earlier receipts and the new observer records.

| A word | Range of $p_a'(0)/e_M(0)$ | $\Pi_a$ per radian | Held highest-frequency moved probability at −1 and +1 |
| --- | --- | --- | --- |
| unchanged | −0.018877 to 0.011873 | 0.14011464 | 0.05522545 and 0.05344141 |
| moved | −0.021359 to 0.013434 | 0.15853776 | 0.06994710 and 0.06792848 |

All 52 divisions resolve, with $|\sin X|>3.5\times10^{-5}$. The largest error across **100 held moved probabilities** is $1.07\times10^{-12}$. All driven and marked B forecasts agree within $2.15\times10^{-12}$. The rectangular sum agrees with the separately measured waveform within $1.20\times10^{-11}$ rad. Giving the highest frequency a synthetic 50% excess gain misses by more than $10^{-5}$ for both A words.

These are numerical residuals on calculated probabilities. Allowing one division of $10^{-12}$ on each new probability and field reading, the isolated contrast magnitude above 0.98 gives $|\Delta g|<3\times10^{-12}$. All local wave samples have magnitude below 0.25. Thus $|\Delta X|<10^{-11}$ rad and the division by $\sin X$ gives uncertainty below $1.1\times10^{-7}$ on each $\Pi_a$, using $|\Pi_a|\le1/4$. The coarser free frequency calibration is used only to check the waveform, never in the gain estimate. No finite shot precision is claimed.

The pair is polarizable on this commissioned contact. Its response per initial field measures a rectangular exposure. The apparent onset has no independently identified connection to a charge size. This excludes intrinsic dispersion in this particular two-word, one-echo comparison. Other preparations and dynamical contacts remain open.

From the RER root, use the same environment as [the other checks](README.md#reproduction).

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_23/pair_response
python3 -B "$p/incident.py" --read-only
OPENBLAS_NUM_THREADS=1 python3 -B "$p/incident.py"
~~~
