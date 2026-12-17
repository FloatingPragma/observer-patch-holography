# Does the same cell move?

**2a · Yes on controlled launch records.** The [six-home v5 guide](README.md) permits a reversible translation of a whole unknown Cartesian cell using a retained launch flag. No local detector needs the radius or the unknown displacement. Erase the flag before control and even a single outward displacement at unchanged affine volume is impossible for a channel acting on this detector alone.

**2b · The physical conclusion.** For the full records the translated cell has unchanged Fisher volume. For the detector with the flag hidden its Fisher volume changes. The two readings differ despite exactly the same BD pulse availability. Identifying the coarse detector volume with the mechanical strain of an adiabatically followed cell therefore needs a further comparison. The [pressure theorem](PRESSURE.md) remains conditional.

[Receipt with manifest and extract digests](transport.json) · [Experiment](transport.py) · [Controls](test_transport.py)

## Move the same tagged opportunities

Condition on the AC opportunity of probability $q=1-p$. Use fresh copies for all final readings. Each trial retains a launch bit $F$. Its frequency $t=1/16$ within AC is independent of the unknown offset $u$. Hold fixed which trials have that bit throughout a forward and return pass. Write $e$ for the positive Z pole, A. Prepare the following conditional mixture, using the [same signed launch and analyzer](../sky/sky.py) as the sky comparison.

* With weight $2/32$ flag C, the negative Z pole.
* With weights $27/32$ and $1/32$ keep unflagged A and C.
* The remaining $2/32$ carry an unflagged unknown signed pole or mixture with mean $16u$. This covers the solid octahedron $\|u\|_1\le1/16$.

On the flagged copies alone apply two AC visits, a swap. Apply two further visits to return. All BD opportunities stay untouched. The sign tests at the exterior and receiving banks on separate copies give
$$
 3e/4+u\ \longrightarrow\ 7e/8+u\ \longrightarrow\ 3e/4+u.
$$
All six vertices pass with numerical residual below $10^{-12}$. Mixture linearity supplies every interior point. The receiving team does not receive the launch bit. The controller needs only that bit. The choices and preparation of the six poles are supplied follow-ups. Keep the helper preparation failures separate from the prepared AC ensemble.

If the switch instead uses an independent bit of the same frequency on AC, the centre moves to $21e/32$. **Both protocols have the same pulse frequency and the same mean activation at the centre** for every $p$. The correlated flag is a resource. It can be hidden from the receiving team even though its correlation is essential to the translation.

**Work control.** The tagged sharp input contributes $k=\pi/4$ per AC visit in the [native exchange convention](../ledger/README.md), also on the second visit by commutation. Subtract common field phase. The forward activation has mean $2ktq=kq/8$, derivative $-k/8$ in $p$. The return adds the same positive action. The derivative of BD availability stays $k$. These are accumulated generator means. Neither a zero net thermodynamic work claim nor a heat leak follows from them. A flag-controlled selection, preparation, clock and reversible work reservoir are distinct costs. The pulse reader does not measure the reservoir balance.

## Which volume changes?

Let $G(x)=I+xx^\top/(1-|x|^2)$ be the AC Fisher metric in the three means. Suppress the common $L^2$. With the flag hidden the two metrics are $qG(3e/4+u)$ and $qG(7e/8+u)$. At the centre the spatial volume ratio is $\sqrt{28/15}$. The static lapse ratio $\sqrt{15/28}$ exactly cancels it in the proposed Killing volume.

With the bit visible the tagged part carries zero derivative in $u$ and the untagged conditional mean is $b=13e/15+16u/15$ in **both** readings. The full bit-resolved metric is therefore $qG(b)/(1-t)$ before and after. This result uses only the extra binary record, without exposing the other launch labels. The reversible operation preserves this metric. A change in how much information survives hiding a fixed bit suffices to produce the entire coarse volume effect. Conservation of the tagged inventory and of BD availability by themselves cannot select the pressure contribution associated with the coarse volume. Test the signed work on the same marked carriers against these two different volume predictions, including controller exchange.

## Sharp control if the instrument has no launch information

For a fixed, deterministic single-copy AC operation with settings independent of the unknown offset, no correlated helpers and fixed AC exposure, the means transform as $x\mapsto Mx+b$. Let $B=|b|$. Mapping the ball into itself gives $r'\le (1-r)B+r$ by convexity. Complete positivity gives the sharper volume bound
$$
 |\det M|\le(1-B)^2\le \left(\frac{1-r'}{1-r}\right)^2
 \quad(r'>r).
$$
Indeed rotate output axes so $b=B e$ and input axes so the last row of $M$ is $(0,0,m)$ with $0\le m\le1-B$. The transverse real-linear map in complex notation is $z\mapsto \alpha z+\beta\bar z$. Positivity of the two opposite-corner principal minors of the channel's Choi matrix bounds $|\alpha|^2,|\beta|^2$ in some order by $((1\pm m)^2-B^2)/4$. Each is at most $1-B$. Multiply $||\alpha|^2-|\beta|^2|$ by $m$ to obtain the claim.

The guide attains the bound. Apply one CH visit, read H, and on a click return H through C to A by four visits. All branches count. The terminal means are
$$
 (x,y,z)\longmapsto ((x+y)/2,(y-x)/2,(1+z)/2).
$$
This sends $3e/4$ to $7e/8$ with volume ratio exactly $1/4$. A helper click occurs on $1/16$ of AC trials. The additional mean activation is $kq(1/8+4/16)=3kq/8$. Undoing CH coherently without measuring returns the original radius. Retaining only the empty-helper outcomes gives radius $13/15$, with AC acceptance $15/16$. Reversing the filter on the opposite rail restores the accepted AC input with joint probability $1/2$ while all BD trials pass. The unequal opportunities must be retained.

More generally, for a reversible heralded single-Kraus filter $K$, success $s$ gives $1-r'^2=|\det K|^2(1-r^2)/s^2$. The normalized affine-fractional map has Jacobian determinant $|\det K|^4/s^4$, by homogeneous four-coordinate normalization. Thus reversible conditioning also changes affine volume at every different radius.

For collective channels without correlated side information mapping $n$ independent inputs to $m$ independent outputs at unchanged arm probability, any output measurement pulls back to an input measurement. Additivity of directional Fisher information on independent copies therefore gives $mJ^\top G(x')J\le nG(x)$. Taking determinants, unit affine volume requires $n/m\ge(28/15)^{1/3}$ for these two centres. A pure translation needs at least $28/15$ by the radial component. The flag supplies exactly the type of extra record outside this hypothesis. No restriction on arbitrary programmed preparations follows.

From RER run

```sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skystress.transport
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skystress
```
