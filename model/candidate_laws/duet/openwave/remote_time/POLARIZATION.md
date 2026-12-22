# Can the receiver reconstruct the incoming hand?

On [Duet](../../SPEC.md) the two upper components accumulate the same phase on a ready answer. A receiver can still learn their relative orientation from repeated preparations. On 1,243 trips with a detour, using the reported turns lowers the sum of squared prediction errors by **58.95** compared with using the last setting alone. The final law remains open.

## 1 · Substrate

Use the [3,072 published encounters](../calorimeter/LATE.md) of the double at 0 and the vacancy at 1 on L0. This is a retrospective split. The four preparatory groups are supplied. Hide the guide, message convention and simulator predictions. Keep the port turns since release, including holds, the last setting and receiver 1's tag. The [reader](polarization.py) checks the digest of the original archive. It opens the prepared axes only for the final comparison.

## 2a · Observer measurements and effective fields

A tag 4 at home 1 gives $Y=1$. All other tags give zero. Let $W$ be the product of the recorded turns on the double through cancellation. For the upper ray $(a,b)=W^\dagger e_4$ form the row

$$x=(2\operatorname{Re}(\bar a b),2\operatorname{Im}(\bar a b), |a|^2-|b|^2).$$

By [upper transport](RECOVERY.md), the conditional mean of $2Y-1$ is $xv$ for a common launch polarization $v$ within each group. Earlier choices and readouts have the same probabilities for every upper ray in that group. Estimate $v$ by least squares on the 1,829 trips where the double never left 0 before cancellation. All four matrices $X$ of analyser rows have rank three. Clip the estimated vector to the closed unit ball by radial projection. Use $(1+xv)/2$ on all remaining trips. The comparison uses $(1+\text{hits})/(2+\text{trials})$ from the direct trips in each group and last setting.

| Group | Direct | Detour | Hits on detours | Predicted | Last setting only | Reduction in squared error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 446 | 325 | 68 | 62.05 | 26.58 | 17.21 |
| 1 | 447 | 299 | 150 | 148.26 | 131.17 | 20.59 |
| 2 | 481 | 299 | 125 | 122.30 | 126.51 | 14.19 |
| 3 | 455 | 320 | 267 | 262.05 | 299.73 | 6.97 |

For the **unprojected** estimate each coordinate has simultaneous 99% error radius $\sqrt{2\log(24/0.01)[(X^T X)^{-1}]_{jj}}$. Condition on the analyser rows and apply Hoeffding's inequality to the independent signed outcomes with the least squares weights. Sum the two tails over twelve coordinates. The radii range from 0.220 to 0.986. All prepared coordinates fall within these wide bands. A single terminal bit cannot identify a polarization.

## 2b · Observer comparison

The holders supply the sequence of shared turns and 1 supplies the outcome. This tests a transported orientation. A common scalar phase on the two components cannot be measured this way. The [Counterturn comparison](../../experiments/duet_counterturn/README.md) changes the law at that step. The native controls for its two releases are [the first packet book](upper.bin.gz) and [the wait comparison](upper_waits.bin.gz). Their preparation differs from the earlier four guides.

~~~sh
python -m model.candidate_laws.duet.openwave.remote_time.polarization
~~~
