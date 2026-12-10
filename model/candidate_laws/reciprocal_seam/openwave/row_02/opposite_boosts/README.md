# Weighing the same charge from opposite directions of motion

Two observers moving past the same freely released charge can, in principle, infer its energy from their signed mechanical momentum readings. They must survey their relative motion, calibrate their momentum detectors and establish that those detectors read components of the same conserved material four-momentum. The present cap experiment supplies field readings. The calculation below identifies the additional record that would determine the energy. **OW-02 is Open.** [Finite proof and error bounds](OppositeBoosts.lean) · [Row criterion and existing tests](../README.md)

## Which two numbers determine energy?

The central station identifies the same charged excitation on matched preparations. Two moving stations measure signed momentum along one marked axis, using the same orientation. Each station accounts for the impulse to its support and any outgoing field. Their clocks and light signals independently fix the opposite rapidities $-\eta,+\eta$ and the signal speed $c$. For example, in a calibrated longitudinal Lorentz chart two oppositely directed beams of equal central frequency give a Doppler ratio $e^{2\eta}$ on a single moving receiver. Relating this optical rapidity to the material momentum transformation is a separate premise. The photon Doppler calibration and every material preparation must refer to the same frame correspondence.

Let $E$ be the energy in the central frame and $p$ the component of its momentum along the marked axis. On the material boost law the moving pointers with a common zero $z$ read

$$
 q_- = p\cosh\eta +(E/c)\sinh\eta+z,
 \qquad q_+ = p\cosh\eta -(E/c)\sinh\eta+z.
$$

Subtracting the two readings removes the unknown central momentum component and the common pointer zero. For $\eta>0$,

$$
 E=\frac{c(q_- - q_+)}{2\sinh\eta},\qquad
 (q_- - q_+)_{2\eta}=2\cosh\eta\,(q_- - q_+)_{\eta}.
$$

Freeze the first estimate and compare the second difference at independently calibrated double rapidity. Each pair can have its own common zero. Identifying this central-frame energy itself as the rest energy requires a central rest measurement. A transverse-moving charge can give exactly the same longitudinal pair as a resting one of equal energy. If independent central ranging and momentum calibration bound the **total** momentum by $P$, the positive mass-shell relation gives $E-cP\le E_0\le E$. Exact rest gives $E_0=E$. At nonzero momentum a separate measurement of the full momentum magnitude also suffices on that shell, with $E_0=\sqrt{E^2-c^2|\mathbf p|^2}$. The pointer theorem holds for arbitrary central momentum even before that rest test. [Opposite-boost theorem](OppositeBoosts.lean) · [Same-tag radar and its time-history limit](../tagged_radar/README.md) · [Independent kinetic-work inverse](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

## Calibration and a control that can fail

Denote the measured pointer difference by $D$. Let $B$ bound the sum of the two pointer errors and their *differential* zero error. At known $c$ and $s=\sinh\eta>0$, the inferred energy has error at most $cB/(2s)$. With independent intervals $c_l\le c\le c_u$, $0<s_l\le s\le s_u$ and positive energy, a conservative interval is

$$
 \frac{c_l\max(0,D-B)}{2s_u}\ \le E\le
 \frac{c_u(D+B)}{2s_l}.
$$

If the two instruments A and B have different stable zeros, exchange their roles on matched preparations. Write $D_{AB}=q_A(-\eta)-q_B(+\eta)$ and $D_{BA}=q_B(-\eta)-q_A(+\eta)$. Their half-sum cancels both zeros exactly. Their half-difference measures the offset difference. Repeat both assignments at $2\eta$. The held half-sum must grow by $2\cosh\eta$ even if the stable offsets differ between the first and held rounds. Check each instrument’s gain and the stability of its own zero under reversal. A velocity-dependent pointer bias common to both detectors can survive the crossover.

As an exact instrument control choose units $c=1$, $p=0$, $E=1$, $\eta=\log 2$, and give A and B fixed zeros $+2$ and $-1$. The signed differences are $9/2$ and $-3/2$. Their mean recovers $3/2$, giving $E=1$. At double rapidity the two differences are $27/4$ and $3/4$, with mean $15/4$ as forecast. These are design values for a calibrated moving apparatus. [Crossover identity and held prediction](OppositeBoosts.lean)

Whenever the two zeros are free, an increase $\delta$ in $E$ accompanied by shifts $-(\delta/c)\sinh\eta$ and $+(\delta/c)\sinh\eta$ in the two zeros preserves **both** readings exactly. These alternatives survive any number of frames with uncalibrated independent zeros. A whole apparatus that shares a moving controller can also carry momentum. The tagged charge, the field and the support need separate custody and impulse records on the tested process. [Exact pointer ambiguity](OppositeBoosts.lean) · [Field-energy and support accounting](../closed_field_work/README.md)

## Two assignments giving the complete existing cap receipt

On released Level 2, owners 1 and 66 recorded a transfer of one electric charge unit. The two field apertures registered 0.295584583 and 0.420801577 nats for the circulating component and zero for the static component. The independent pair echo inferred 0.400180223 field-energy units in the static component. The cap calibration on Level 4 gives 0.9973 with standard deviation 0.0131 relative to the magnetic field boost normalization. The two Level 2 aperture angles specify which face records each observer received. The records contain neither a measured relative velocity nor a reading of the charged stock’s mechanical momentum. [Underlying cap and pair-echo readings](../../row_30/cap_reading/readings.json) · [Cap construction, calibration and field-history proof](../../row_30/cap_reading/README.md)

Take any candidate energy assignment $H$ and replace it by $H+N_W$ in the same native work units, where $N_W$ counts weak constituents. The archived one-charge tag gains one assigned unit. The whole birth cohort has the same total $N_W$ on every alternative. Every pulse probability, outgoing field reading, cap entropy, fixed-load interference and closed work contrast in this comparison is identical in the two assignments. The field step, the charges and the calibrated pointer operations are unchanged. This gives two explicit assignments to the **same** complete receipt. Under the additional material boost law their predicted pointer differences would differ by $2\sinh\eta/c$. In units with $c=1$, a designed rapidity $\log 2$ would separate the two differences by $3/2$ momentum units and $2\log 2$ by $15/4$. Those numbers specify a prospective discriminator. [Native conserved-sector proof](../native_mass_identifiability/NativeMassIdentifiability.lean) · [Boost discriminant](OppositeBoosts.lean)

Two further measurements fix energy *differences*. On the confined charged ring the first clock transition is 0.66263–0.71899 radians per exchange action and an independent work meter gives 0.64245–0.73562 exchange-energy units. On the neutral guide the two moving lines predict a stationary transition of 0.000159802–0.000160591 exchange-energy units above the prepared lower mode. A stationary clock gives 0.000159884–0.000160424. Adding one unit per conserved constituent preserves both transitions. [Charged ring](../stationary_recoil_lines/README.md) · [Neutral held stationary reading](../../row_30/inferred_rest_gap/README.md)

This is a structural test using existing records from release `20261203-electric-seams-v1`. The [run manifest](../../../runs/manifest.json) SHA-256 is `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The Level 2 archival manifest used for the cap audit has SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. The cited cap receipt has SHA-256 `d65f8951940675d0743aca83fdeefcd121dfd94280b75642bf189569d6081702`. From the RER checkout, verify the algebra with

```sh
cd Lean
lake env lean -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_02/opposite_boosts/OppositeBoosts.lean
```
