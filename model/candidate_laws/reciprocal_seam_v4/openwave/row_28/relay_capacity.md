# Does a finite receiver alphabet determine the horizon entropy?

**The five receivers can distinguish exactly six messages from sharp binary preparations.** This count multiplies exactly on independent groups, even if the encoder selects whole strings jointly. At 5% average error the same reader still falls short of the calibrated quarter area per group. With coherent preparations it can read twenty messages at fixed stock. These opposite results test the proposed dictionary between records and area.

[Receipt](relay_capacity.json) · [Exact calculation](relay_capacity.py) · [Native checks](test_relay_capacity.py) · [Decoder bound](RelayCapacity.lean) · [Horizon comparison](census.md)

## 2a · A Level 202 comparison

Use the [certified supplier route](../slice202/guide_alias.md) of release `20261203-electric-seams-v1`, seed 2026120202, radius 13,952, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The first qualifying six start at guide index 22.

    site          0           1           2           3           4           5
    offset   1372059811  1372059810  1372059857  1372059868  1372059871  1372059869
    priority        23          21          25           4           5

Prepare vacancy 0 or neutral upper 1 independently at each position as directed by the encoder. Allow all 64 sharp words including changes in stock. Keep zero electric field and hold all other contacts. Each holder counts continuing records from the agreed release. Priorities give A on 12,34 then B on 01,23,45 then A again. At count three the five holders except site 3 read their local bits and pool them in site order. This follows the [missing letter test](../row_26/letter_blanks.md) with the neutral alphabet. No sender, prior word, operation label or answer at 3 is available to the decoder.

There are 55 such windows along the deposited 2,049 holders. Taking the first available window at each step leaves 47 disjoint groups. The [native test](test_relay_capacity.py) verifies all selected schedules and compares all 64 rows on the first group against direct v4 evolution. This is a prepared follow-up. The guide supplies the addresses and priorities. The original primary contains no such launch survey. Isolation, freely chosen inputs and the terminal comparison are supplied.

## Exact code and finite error

The seven exchanges each act by (I+iS)/(1+i). Add coincident amplitudes before squaring and sum probabilities over the missing bit. The arithmetic uses integer real and imaginary parts and denominator 128 for probabilities.

    Input code       000000  000100  011011  011111  100100  111110
    Output cover      00000   00100   01001   10111   11010   11111

The input words have disjoint output supports. Each of the 64 possible inputs has positive probability of at least one answer in the output cover. Consequently disjoint supports cannot number more than six. On m independently propagated groups the Cartesian power of the cover meets every product support and the power of the code achieves 6ᵐ. Classical mixtures cannot evade this bound since their supports are unions. The 47 groups therefore admit 6⁴⁷ messages with no error.

For a stronger check let Q be the positive comparison probabilities given by the receipt's 32 weights in binary order divided by their sum. The weights were chosen after inspecting the channel. Exact verification suffices for the bound, without any optimality assumption. For every input x with output law Pₓ,

    Σᵧ Pₓ(y)² / Q(y) ≤ K = 75071/7680.

On m groups this sum with the product reference is at most Kᵐ by multiplication, also for classical mixtures by convexity. For M uniform messages and decoding probabilities dₓ(y), Cauchy–Schwarz over messages and outputs gives

    (M × success)² ≤ (Σₓᵧ Pₓ(y)²/Qᵐ(y)) (Σₓᵧ Qᵐ(y)dₓ(y)²) ≤ M Kᵐ.

The second factor is at most one since the decoding probabilities sum to at most one for each report. At least 95% average success therefore permits fewer than 11ᵐ messages for every m ≥ 1. The exact bound assumes ideal release and readout, one use per group and no auxiliary channel. It also applies when the readout is further degraded by message-independent processing.

**Change the admissible launches.** Choose any target word with three uppers. Prepare its inverse image under the same three-count unitary as a supplied coherent launch. All twenty such targets give distinct five-bit reports since total stock determines the missing bit. The native test checks every launch. This control uses the same release and detector and supplies a message-dependent coherent encoder. It shows why a bound for sharp inputs cannot be applied to the unrestricted law.

## 2b · What a horizon identification would require

On the [quarter-area hypothesis](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L58-L89) the stipulated pixel P★ gives 6P★/4 = 2.4464523621 nats per six cells. Exponentiating gives between 11 and 12 messages per group as an entropy density. The sharp reader falls below that rate even allowing the 5% error. The coherent alphabet exceeds it.

This excludes a specific extrapolation at **fixed Level 202**. Suppose the complete horizon repertoire were exactly that of independent copies of the sharp reader, once per disjoint six cells and at most two extra free binary cells. With C=20×4²⁰²=6m+2, its repertoire at 5% error would be at most 4Kᵐ/.95², below exp(C P★/4). The two extra bits multiply the second-moment bound by four. Even 4×11ᵐ is too small for this m since exp(6P★/4)>11.5 and (11.5/11)³²>4. Conversely, independent coherent codes on all groups would exceed the same entropy budget. No such tiling, message policy or joint horizon receiver was measured.

The [Level 4 letter score](../row_26/letter_cost.md#2b--does-successful-delivery-fix-the-calibration) concerns three colours with settings and a first letter available. The binary channel here supplies neither that side information nor the earlier score or a proper area. Combining their counts cannot calibrate an area unit.

The [public capacity theorem](../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex#L172-L210) bounds distinguishable records on a specified carrier. Equality with horizon entropy is an extra physical identification. The local comparisons do not establish the repertoire of one late observer, its persistence across continuations or its causal reception boundary. Thus neither the census nor the code distinguishes the [two candidate horizons](census.md#a-test-on-one-shell) or measures Λ.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -m "$m.relay_capacity"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_relay_capacity"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_28/RelayCapacity.lean)
~~~
