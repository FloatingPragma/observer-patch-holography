# OW-30 · Can one receiver read a massive matter wave?

[Compare two wavelengths](cross_pitch.md) · [Remove the launch angle calibration](free_phase.md)

[Specification](../../SPEC.md#release-and-detection) · [Seven-receiver reconstruction](../../research/holography/receivers/README.md) · [Preparation and decoder](wave.py) · [Raw probabilities](wave.json) · [Checks](test_wave.py) · [Independent review](REVIEW.md)

**2a · Finite follow-up.** On each charged copy receiver 1597150790 asks one binary question. Is the negative charge here? A sharp local launch gives the gap. With moving launches the same receiver reads the signed spatial phase at count 2 and the temporal frequency separately at counts 4, 5, 7 and 8. A separate run asks for colour 2 among 1s, with no charge contrast, to calibrate the speed. Across the two backgrounds and twelve nonzero signed settings through $|k|=.1$, the squared frequency agrees with $\delta^2+c^2 k^2$ within **.026%**. At $|k|=.4$ it falls short by over **.48%**. Frequencies are half the relative rotation per three continuing writes.

| Field $f$ | Sharp gap | $\omega(.025)$ | $\omega(.05)$ | $\omega(.1)$ | $\omega(.4)$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| −1 | .034829 | .039059 | .049629 | .078814 | .284056 |
| 0 | .104463 | .105950 | .110290 | .126161 | .300789 |

The [v4 test](../../../reciprocal_seam_v4/openwave/row_30/README.md) used joint terminal phase analysers and an imposed cell ruler. Here the preparations carry relative phases, the terminal questions are local occupations, and observer 0 checks the guide ruler by returns. The v5 wait contributes to the gap.

## Which records set the ruler?

Use [Level 202](../../cloud/receipts/level202-r13952/manifest.json), job `20261216-v5-r13952-02`, seed 2026120202 shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Match each [central appointment](../../cloud/receipts/level202-r13952/catalogue/central.json) and all seven [first counts](../../research/holography/receivers/central.json). Add 1597150000 to these names in path order.

    (1118 1119) (1117 1114) (1115 1113) (790 796) (785 1106) (1107 1105)

On fresh copies isolate these eleven consecutive links. The repeating layers A, B, C have left indices $(0,4,8)$, $(1,3,5,7,9)$, $(2,6,10)$. Use a lower 5 among eleven uppers 4. For placement $x$ use rightward fields $E_j=f_j+3[j<x]$, with $f_j=f$ on even links, $-3-f$ on odd links and $f_0=3+4f$. The end adjustment lets the two parked chords from 0 to 5 and 9 balance at 0. The other exterior fluxes in the receipt are supplied and held. For example, seat 6 needs −1 or −3 in thirds on its unused side. The archived 790–791 gateway abstained. No archived measurement supplies that balance.

All placements have the same public primary tape of single loads and blank private memories. The primary leaves each branch’s own electric registers unchanged. Their absolute values differ between branches. Keep the registers coherent, without an additional record of their values. A sharp initial reading could identify the launch site.

**2b · A guide length.** On separate copies observer 0 (1118) launches the lower at home. At first arrival ask position $j$ for the charge and then home for its return. The earliest joint yes occurs at $3j+1$ on the sender's clock, **one additional visit per link** from its first contact. Indeed consecutive link slots differ modulo three. Their forward and reverse waits sum to three and the turning link needs three to recur. The forced path probability is the product of the squared hop probabilities for all crossed links times the probability to stay on the next outward link if present. All 22 returns exceed $2.3\times10^{-7}$. For positions 9–11 the usual projected coordinates coincide but the returns have distinct dates. Use two such links per cell. These are isolated route lengths. Shortcuts on the larger panel, proper length and a shared clock beyond the supplied continuing-record alignment are separate questions.

## How the single-site decoder works

Write $g=\pi/4$, $d=(2f+3)/72$, $u=\sqrt{g^2+d^2}$, $a=\cos u+i d\sin u/u$, $b=g\sin u/u$, $p=b^2$. Moving from even to odd raises the interior diagonal by $2d$. Set $G$ to phases $(0,d,d,0)$ repeated, and call the state just after A the start of a return. Supply the inverse first layer at preparation so this start has cell amplitudes $G(-e^{ik})^j v/\sqrt6$ for cell $j$. Use three rays $v=X,Y,Z$ proportional to $(1,1),(1,i),(1,0)$. No pulses follow the primary. The supplied inverse acts within pairs and does not depend on pitch.

Remove $G$ and common phases. B couples neighbouring cells. C then A apply one within-cell contact and one idle electric phase $D=\mathrm{diag}(1,e^{-2id})$ in either order. $G$ is constant across each B link and brings the within-cell products $DU,UD$ to $D^{1/2}UD^{1/2}$. The two determinant-one matrices in application order are

$$
Y_k=\begin{pmatrix}a&-ib e^{-ik}\\-ib e^{ik}&\bar a\end{pmatrix},
\qquad X_d=\begin{pmatrix}a e^{id}&ib\\ib&\bar a e^{-id}\end{pmatrix}.
$$

A return has $M=X_dY_k$, so $\cos\omega=\mathrm{Re}(a^2 e^{id})+p\cos k$. This calculation applies at the chosen stops. The even seat of cell 3 uses cells 2 and 3 after B. Through two returns these have complete input cones. Cell 0 enters only through its prepared output after the initial A. A third bulk return would need an end check.

* **Sharp calibration.** Launch the lower at seat 6 before A. A only waits there. The local probabilities at counts 4 and 7 are $R=(1-p)^2$ and $T=(1-p^2)^2-8p(1-p)h^2$, where $h=\mathrm{Re}(a^2e^{id})>0$ on these settings. These follow by taking the constant spatial coefficients of $M$ and $M^2=2(h+p\cos k)M-I$, respectively $a^2 e^{id}$ and $2h a^2 e^{id}+p^2-1$. Recover $p,h$ and $\delta=\arccos(h+p)$ before the moving trials. Repeat with one 2 among 1s and constant fields across placements. The corresponding $R=1/4$ inversion gives $c^2=1/2$, the slope of $\omega^2$ in $k^2$ on this zero-charge-contrast branch.
* **Space.** At count 2 form $y_0=12(P_X,P_Y,P_Z)-1$ from unconditional occupancies at seat 6. Its second component minus $i$ times the first is $2b a e^{ik}$. Divide by the zero-pitch reading and take the argument. Opposite phases reverse its sign.
* **Time.** Form the same rows $x_n,y_n$ at $3n+1,3n+2$. Stack them with their cross product to make $T_n$. These are the two detector axes after $n$ returns and their normal. Thus $T_n=T_0 O^n$ with a proper rotation of angle $2\omega$. Its first two axes have dot product $1-2p$. Use only $O=T_1^{-1}T_2$, recovering $\omega=\arcsin(\|O-I\|_F/\sqrt8)$ on the short branch. Check $T_0O=T_1$ separately. The measured moving values match $\arccos(\cos\delta-p(1-\cos k))$ within $10^{-12}$ radians.

## Controls and scope

Copying the starting cell or evolving only the electric phases collapses the count-2 fringe. Skipping the idle phase in the interior formula gives gaps .025009 and .075021, both too small. The retained counts are computed probabilities. For raw errors at most $10^{-9}$, each detector axis moves by at most $12\sqrt3\,10^{-9}$, each frame by $51\times10^{-9}$ in Frobenius norm. Its smallest singular value exceeds .999 before error. The inverse and argument bounds give $4\times10^{-8}$ radians each for $k,\omega$ and the sharp inversion gives $8\times10^{-8}$ for $\delta$. The tests propagate these through both headline inequalities. They assume calibrated preparation and detector settings.

For the repeated interior let $H(t)=\omega^2$, $t=k^2$. Then $H'=p\,\mathrm{sinc}(k)/\mathrm{sinc}(\omega)$ with $\mathrm{sinc}(u)=\sin u/u$, and $2H''=H'[L(H)H'-L(t)]$ with $L(u^2)=\int_0^1 x^2\mathrm{sinc}(ux)\,dx/\mathrm{sinc}(u)$. For $t\le.01$, $\omega<.14$. Bounding the sinc factors between $1-u^2/6$ and 1 gives $-.044<H''<-.040$. The two quadratic bounds from the exact tangent certify .026% over the whole ideal band.

This is a local phase gradient over a fraction of an envelope period, with a supplied coherent source, calibrated electric backgrounds and a short frequency branch. The gap depends on the background. Neither an absolute rest mass, long-time propagation nor a three-dimensional relativistic law follows. Run `python -m model.candidate_laws.reciprocal_seam_v5.openwave.row_30.wave` and `python -m pytest model/candidate_laws/reciprocal_seam_v5/openwave/row_30` from the repository root.
