# Does the strength of a driven signal measure range?

**288 and 291 can infer an interior exchange rate after two records.** All initial exterior readings can agree even when this response changes. The first arrivals stay fixed. At five records a phase pulse passes a reciprocity check, while replacing the sender's colour fails it even after allowing independent sender and receiver gains.

[Stationary preparations](../row_26/outside_history.py) · [Calculation](outside_pulse.py) · [Terminal rates](outside_pulse.json) · [Checks](test_outside_pulse.py)

## 2a · What observers compare

Use the [Level 4 guide and fixed exterior](../row_26/steady_source.md) 288–291–290–481–483–480, numbered 0…5. This calculated follow-up uses release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the [ordered reference](../row_26/ordered_reference.md) before A and the [three stationary comparisons](../row_26/outside_history.json), with changes ±D(v)/32. Each pair gives the same unprobed joint readings on 0145 at either stop. The preparations, aligned launches, local addressing and analysers are supplied.

On fresh copies start with A on 12 and 34, followed by B on 01, 23 and 45, alternating. Each holder counts continuing records including waits. Just before A, sender i chooses one command. At the chosen count receiver j tests the same first colour P. Keep every launch and compare hit rates.

* **Sᵢⱼ** is the difference for [signed exposures](port_pulse.md) exp(±iπP/6). Align the preparation chart to put this ray first. No colour is read during injection.
* **Cᵢⱼ** is 3/2 times the difference for a fresh P and an independent uniformly random colour. Discard the previous local colour in both cases. This gives unit contrast for perfect transfer.

The first nonzero counts for both tests on every arm are 2 for 01 and 10, 3 for 14 and 41, 4 for 40 and 5 for 04. The ordering of contacts prevents earlier responses. Five is the earliest common stop for a bidirectional triangle among 0145 from this cut. Any three span at least four links, and one traversal must wait on the first count. These counts are local record delays.

## 1 · Two records suffice for the inner link

Write L,M,F for (I−Swap)/2 on 01,12,02, D = 2i[L,M], and o,m,f for their three odd rates. The wall triple is invariant under common colour rotations. For each command average the common P over the [twelve basis rays](../row_26/one_visit.py), which leaves its mean unchanged. Expand the two turns T₀₁T₁₂, T=(I+i Swap)/(1+i), using mean P=I/3 and mean P⊗P=(I+Swap)/12. The [three resulting effects](test_outside_pulse.py) in order are

    S₀₁   −I/6 + (L+F−D)/4
    S₁₀          (L−M)/4 − D/8
    C₁₀          3(I−F)/8.

The 01 rate after A equals o since the two stationary stops are transposes. Thus the first [transported rate](../row_26/order_wall.md) gives ⟨D⟩=f−o. Consequently

    o = 1/3 + 2 S₀₁,    m = 3 S₀₁ + 4 C₁₀/3 − 4 S₁₀.

Each raw rate error ε costs at most 18ε on m per preparation. Comparing plus with minus yields the following changes. A direct interior odd test supplies the independent check.

| Held fixed | ΔS₁₀ | ΔC₁₀ | Δm |
|---|---:|---:|---:|
| Conserved sum | +.00001575 | −.00018753 | −.00031303 |
| Inner repeat m | −.00005017 | −.00015050 | 0 |
| Central score Q | −.00014969 | +.00020802 | +.00087611 |

## 2b · What survives a gain calibration?

For each contrast y at count five form R = y₀₁ y₁₄ y₄₀ / (y₀₄ y₄₁ y₁₀). If yᵢⱼ is a fixed directed factor times a sender gain, a receiver gain and a reciprocal response Hᵢⱼ=Hⱼᵢ, **R(plus)/R(minus)=1**. The two gains and H may all change with preparation. Each gain occurs once in each product and fixed directed factors cancel between preparations.

| Held fixed | Tag double ratio | Allowing 10⁻⁶ per raw rate |
|---|---:|---:|
| Conserved sum | 1.013495 | 1.01264–1.01435 |
| Inner repeat m | 1.011676 | 1.01083–1.01253 |
| Central score Q | .987007 | .98618–.98784 |

The intervals vary each absolute contrast by 3×10⁻⁶ independently. Phase pulses instead give unity exactly. Indeed each odd sequence U is symmetric and UρU†=ρᵀ at these stops. For the reference this follows from the [simple modes](../row_26/ordered_reference.md) and closure of the weighted common frames under conjugation. For the stationary changes transpose sends BA to AB=A(BA)A†, and likewise for the Hermitian real and imaginary parts of its powers. Transposing the trace then gives

    Sᵢⱼ = 2 Im tr(ρ Pᵢ U† Pⱼ U) = Sⱼᵢ

for real first-colour projectors. An even sequence read from the same starting cut need not give this equality.

This rules out treating the tag change as reciprocal attenuation with those separable gains. A replacement removes local correlations and can change the directional response. The phase symmetry follows from the preparation and protocol alone. The three links are comparisons along one guide. Inferring optical range, proper area or bending still requires an independently calibrated propagation and clock rule.

The receipt stores rates times 10¹¹, by preparation, count 1…5, directed edge and setting. The error allowance describes required resolution, without assuming finite trials achieve it.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.outside_pulse"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_outside_pulse"
~~~
