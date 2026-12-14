# Calibrating the detector with five independent colours

**An arbitrarily long finite record can fail the stress normalization test.** At the proposed unit speed, the most probable blank answer must be over 892 times as likely as the least probable allowed answer. This applies to a common detector on two pressure-matched preparations. A programmed counter can reproduce the desired entropy slopes exactly, and the blank trial reveals where its extra entropy comes from.

[Calculation](blank_gain.py) · [Numerical bounds](blank_gain.json) · [Integer checks](test_blank_gain.py) · [Number of answers](entropy_limit.md) · [Low inner reading](low_inner.md) · [Coherent comparison](stationary_pair.md)

## 2a · A held detector test

On the same Level 4 guide 291–290–481–483–480, use the [correlated reference](contact_clock.md), the low inner preparation and the coherent preparation ψ. On a fourth trial independently randomize the five colours, giving I/243. Keep the same exterior, launch alignment and detector on all four. Denote their complete answer probabilities by P, L, C, Q respectively. Q is the blank calibration. Mix each changed preparation into the reference without keeping a label. All entropy derivatives below use nats per unit admixture at zero.

Use one copy per trial. A fixed finite procedure may include arbitrarily many visits, probes and adaptive operations, provided its ancillas do not know the preparation and all outcomes are carried. At each independently chosen setting it induces positive effects summing to identity on the input. Omit only structurally impossible answers with Q = 0. Apply the bounds per setting, then average with the same known weights.

The reference is (I+D/640)/243. In addition to the [positivity check](test_contact_kernel.py), the integer calculation verifies −286 I < D < 518 I. It separates the conserved colour inventories, checks every omitted block is zero, then checks all leading minors after realifying each Hermitian block. Thus for **every** allowed answer

    a = 354/640 < P/Q < 1158/640 = b.

Write h_C and h_L for the two entropy slopes. A measurable contribution B comes from the detector's own blank distribution,

    B = Σ (L−C) ln Q,
    |h_C − h_L − B| = |Σ (L−C) ln(P/Q)| ≤ ln(b/a) < 1.185153.

The bound uses only normalization and the range of the log likelihood. It holds whatever the number of answers. In particular B ≤ ln(Q_max/Q_min). Estimate B directly by comparing the mean blank surprisal on C and L, using separately calibrated Q. A never-seen rare answer in a finite sample cannot simply be declared impossible. A claimed upper bound needs calibrated support and probability errors.

## 2b · A necessary condition on a spatial reading

Adopt the [outer ball hypotheses](entropy_limit.md). At fixed outer odd rate 1/3 the stationary inner rate changes by δi. The first replies give δE = (0,1,2,1,0) δi with zero flux and zero **change** in longitudinal pressure averaged over the two visits. Each visit contributes (π/2)δi radians of exposure change. If this equals the integrated energy change times the common proper count duration τ, the common conversion from site scores to energies is π/(8τ). This assumes the site profile as well as the total and omits no other changing source.

Assign radii |j|L₀ for j = −2,…,2 and z = L₀/τ in units c = ℏ = 1. The flat ball kernel π L₀(9−j²)/3 gives

    h = (17π²/12) z δi.

The coherent and low trials have i = 2/3 and i ≈ .0959624627. At z = 1 they require h_C ≈ 4.66065 and h_L ≈ −3.31891. It follows that B > 6.79439 nats, or **Q_max/Q_min > 892**. With settings, the bound concerns the weighted mean log range and requires at least one such setting. The ratio still exceeds 892 allowing another .00001 error on each inner probability and .0001 residual on each slope, keeping the outer match and physical conversion fixed. The [test](test_blank_gain.py) carries the low preparation's rounding and line errors separately.

For L alone the required blank contribution Σ(L−P) ln Q exceeds 2.72592 nats, since the other part of −h_L is Σ L ln(P/Q) − D_KL(P∥Q) ≤ ln b.

**Uniform blank.** A stronger check uses C alone. Under uniform Q the rise is at most ln(1/a) + D_KL(P∥Q). For r = P/Q the Taylor remainder

    (r ln r − r + 1)/(r−1)² = ∫₀¹ (1−t)/(1+t(r−1)) dt ≤ 1/2 + (1−a)/(6a)

uses the continuous value at 1. For each positive effect, Cauchy–Schwarz bounds the squared mean of D by its mean square. Summing gives Σ Q(r−1)² ≤ tr(D²)/(243·640²), with integer trace 8200800. Thus D_KL < .052291 and the proposed conversion requires **z < .13828**. No measured proper speed is assumed. The comparison restricts a detector and a mapping of these readings to a ball.

## Control with deliberately supplied entropy

At the active inner contact read its odd or even sign. Conditional on odd only, append n independent fair bits to the log. Choose n = 20 with probability 17π²/(12 ln 2) − 20 ≈ .171675 and n = 19 otherwise. This is an independent recorded setting. Compute entropy conditional on it.

For rate i the entropy is the binary entropy of i plus i n ln 2. At 1/3 the averaged derivative is exactly (17π²/12)δi, the proposed z = 1 calibration on **every** pressure-matched variation. The extra 13.28879 nats per odd answer were chosen from the desired formula. On the blank, even has probability 2/3 and each odd word has probability 1/(3·2ⁿ). Here P = Q and the entire contrast comes from B. Erasing the added bits keeps the contact frequencies but leaves only ln(2)δi.

This illustrates why the slope alone cannot identify the stress. An instrument may have physically meaningful nonuniform blank outcomes. Their origin, the common proper region and the Hilbert-action calibration require independent evidence under [G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.blank_gain"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_blank_gain"
~~~
