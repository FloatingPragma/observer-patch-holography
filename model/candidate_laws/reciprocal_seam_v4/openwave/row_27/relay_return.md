# Can G time two independently tagged returns?

**G can distinguish the mirror settings at H and I after two writes. A local mirror at G reproduces the entire I response.** The count resolves a turn in the apparatus. It supplies no independent optical length to calibrate the [colour survey](../row_26/colour_ruler.md).

[Exact checks](test_relay_return.py) · [First pulse](shared_light.md) · [Mirror and registration](fork_light.md) · [Three material preparations](../row_26/relay_entropy.md)

## 2a · What reaches G

Use G 1549354373, H 1549354375 and I 1549354418 on Level 202, release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. Start the nine holders just before DG with the same GH product lotteries as in the entropy test. On separate copies the local and remote colour readers give GH odd frequencies **1/4, 1/3, 5/12** at the next contact. Hold the material fixed during the field experiment. All three colours have identical charge. With the same longitudinal background, face chart and independent field launch, the [retained field step](../../SPEC.md#what-stays-fixed) has no input from the colour preparation. The following answers therefore hold on **all three**.

G displaces flux by ±ε at port 3. After each field step H8 and I8 independently add their local mirror kicks. For the seam vector r, potential q and mirror sign a=±1 the kick adds a r(rᵀq) to flux. Keep each sign fixed during a trial and compare all four combinations. Use H2 instead of H8 as a held check. The settings, unit gains and one field step per continuing record are supplied. At each selected stop G reads its port 3 electric response on fresh copies. Take the difference of opposite launch means divided by 2ε, subtract the same reading with mirrors off and retain every trial.

Weight these returns by the H sign, the I sign or their product and average over settings. Call the three contrasts H, I and X, indexed by G's write. They all vanish at one. X also vanishes at two.

| H port | H at two | I at two | X at three | X at three if I skips the first kick |
|---|---:|---:|---:|---:|
| 8 | 256/2304 | 289/2304 | 17/216 | 17/432 |
| 2 | 1/2304 | 289/2304 | 17/55296 | 17/110592 |

At two, the return for signs a,b is aH + bI. All four means differ. If I skips its first kick its own contrast vanishes at two and becomes (17/48)(403/864) at three. Only one order of the two mirror actions still contributes to X there. Absolute error at most .00005 in each normalized, subtracted mean resolves even the smaller shift in X. With exact settings this follows from ε/40000 per raw mean. This is a resolution target on repeated trials.

## 1 · A check without the mirror gains

Write g=F−C for G3 in the [three-face notation](shared_light.md). The I8 vector is −g. H8 and H2 use U−C and F−U. The first transfer between vectors r and s is j(r,s)=rᵀDs, with D the inverse face weights divided by three. Thus j(g,g)=17/48. For either H vector r, j(r,g) is 1/3 or 1/48 respectively. With fixed gains α,β multiplying the signs, reciprocity gives

    H₂ = α j(r,g)²,      I₂ = β j(g,g)²,
    X₃ = 2αβ j(r,g) j(r,−g) j(−g,g),
    j(g,g) X₃ = 2 H₂ I₂.

Both orders use three single-step transfers. Terms missing either mirror cancel in X. The calculation leaves the weight and exterior couplings of U symbolic. Changing from H8 to H2 at the same gain reduces H₂ and X₃ by 256 while preserving the first return count.

## 2b · What can serve as a clock?

The two mirror labels identify two distinct controls. They do not imply separate travel paths. Since (−g)(−g)ᵀ=ggᵀ, moving the I operation to G3 with the same settings at the same steps preserves **every field update**, even with H active. The independent choice of a sign at I is an extra recorded fact. The equivalence concerns the field given that choice, without assuming G could guess I's sign.

Under a separate hypothesis of direct travel, prompt reflection and final rounding alone, two returns in bin two would give durations in (1,2] on a uniform G clock and a ratio in (1/2,2). Neither that hypothesis nor an elapsed proper time follows here. The skipped kick shows that turn timing can change while the registration stays fixed. The local replacement prevents even exact field returns from establishing a distinct optical leg to I. A physical comparison still needs an independent aperture and propagation sensitive to the same material variation. No simultaneous free evolution of matter and radiation, or absence of gravity, follows.

From RER run `.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_27.test_relay_return`.
