# Independent reconstruction of the elicitation study and rounding checks

The program reads the public file cited by Kong, Wang and Wang (2024). It prints aggregate results. The participant records are not redistributed. Retrieve the original bytes from https://raw.githubusercontent.com/EconCSPKU/Probability-Task-Data/759b8ffe302d6b6669f9777f21c687137e99dc45/data.txt and run

```sh
python3 -B reconstruct.py /path/to/data.txt
```

Python 3.12 with NumPy was used. The program verifies Git blob `d1ba8a17ba552ce49e7be8724361c1ce3e02d404`. The file's SHA-256 is `7ecfcaa45022d8a49818eb34c91fbb7d897dff76908ec61c117d8d2e55b207de`. The output starts with an audit, then a CSV table. The final five entries in each row give a design reaching the displayed maximum. They are the prior, the first channel's conditional red probabilities given states 1 and 0, and the second channel's corresponding probabilities, all in tenths.

## Design

The data have 289 anonymised participants and 17,340 reports, agreeing with the repository description. Each contributed one red and one blue answer for each of 30 cases. The code verifies that each participant-case has both answers, that case codes match the channel parameters and that all 729 possible cases occur. The number of participants per case ranges from two to 27. The paper reports 291 completers. The available file does not explain the difference.

At a fixed prior k/10 the design includes 81 channels with red probabilities a/10 in state 1 and b/10 in state 0. We enumerate every unordered pair of channels with repetition, then assign two distinct participants who answered the corresponding cases. When the channels coincide both participant orders enter, giving identical losses under exchange. The 29,889 designs contribute equally, with 4,212,899 participant assignments before exclusions. These assignments reuse participants and reports extensively. They do not provide independent replications.

For each participant assignment the code averages the four possible colour combinations with the probabilities specified by the design. Given first and second channel numerators (a,b) and (c,d), replace a numerator j by 10−j for each blue draw in its channel. Put u = kac and v = (10−k)bd. The draw probability is (u+v)/1000, and the target probability of the left box is u/(u+v). The code scores the squared difference between the aggregate of the two elicited answers and this target, then averages over assignments within a design. This reconstructs a model-weighted comparison of actual elicited probabilities. No realised event outcomes enter the calculation.

For t = (x+y)/2 and m = o(x)o(y), where o(x) denotes odds, F has output odds m(m+3)/(3m+1). Arithmetic averaging gives probability t. Average-prior has odds m/o(t). Geometric odds and the logit rule give odds m raised to 0.5 and 0.5168 respectively. The KWW_i rules use odds m o(t)^(1−i/5), corresponding to the paper's balancing parameter i/10. All rules use the common forecast at equal certainties. Computations use double precision and unrounded probabilities, apart from the explicitly rounded checks.

## Conflicting certainties and reproduction

The data give 32 contradictory colour combinations in 23 participant assignments, affecting 21 designs. The paper reports excluding 44 pairs. Its Appendix G reports 4,218,968 comparisons at the report-pair level. The alternative convention in [the exclusions note](exclusion/README.md) recovers 44 by counting identical-channel pairs once and dropping assignments with any simultaneous endpoint reports, including matching certainties. This does not determine the authors’ procedure. It leaves the other count differences and the mean-loss discrepancies unresolved. The following conventions make the sensitivity explicit.

| Mode | Treatment |
|---|---|
| half | Use 0.5 when one participant reports certainty and the other reports impossibility. This is the main comparison. |
| pair_drop | Omit every affected participant assignment and average over those retained. |
| event_drop | Remove the contribution of conflicting colours without changing denominators. This diagnoses a possible implementation convention. |
| event_renorm | Condition the draw on non-conflicting colours separately for each assignment. |
| signal_mean | For each colour combination average over participants with compatible reports, then apply the original colour probabilities. |

With all five conventions, the 11 published maxima in Table 3 match to four decimals, and none of its 11 means do. For F the mean ranges from 0.06478354 to 0.06478543. For arithmetic averaging the range is 0.06283960 to 0.06284018. The treatment of conflicting certainties therefore does not account for that ranking. The public file cannot establish why the paper's other numbers differ.

## Participant influence

Run `python3 -B influence.py /path/to/data.txt` for the primary convention. The program evaluates five rules independently, using a probability lookup table. Each assignment receives the product of its two participants’ weights, initially one. Each design loss divides the weighted loss sum by the sum of the weights within that design. For each rule minus arithmetic averaging, `dispersion` is the Euclidean norm of the derivatives of the equally weighted contrast with respect to the 289 weights at one. This measures local sensitivity and carries no sampling interpretation. The paired deletion changes compare the remaining sample with the original one on the same surviving designs. The post-deletion columns give the actual contrast after removing each participant in full. Two participants each remove one design if deleted. The fraction-better column ignores improvements smaller than or equal to 1e−13.

## Rounding check

The final three modes replace elicited answers with Bayesian reports generated from the known case specifications and rounded to the nearest 1, 5 or 10 percentage points. The program rounds integer ratios directly, breaking exact ties towards the even multiple. All modes use 0.5 for opposite certainties. The omniscient target always uses the original signal probabilities.

| Grid in percentage points | F mean | F maximum | Arithmetic mean loss | Arithmetic maximum |
|---|---:|---:|---:|---:|
| 1 | 0.00778824 | 0.01913896 | 0.00911785 | 0.04000000 |
| 5 | 0.00794390 | 0.02029416 | 0.00927258 | 0.04000000 |
| 10 | 0.00826745 | 0.02622449 | 0.00929223 | 0.04000000 |

Rounding Bayesian reports in these three ways preserves F's lower mean relative to arithmetic averaging on this design. The human results reverse that comparison. This check cannot distinguish cognitive, task-specific or other reasons for participants' answers. Finite-design maxima do not bound regret on other experiments.

## Sources

Kong, Y., Wang, S., & Wang, Y. (2024). *The surprising benefits of base rate neglect in robust aggregation* (Version 1) [Preprint]. arXiv. §§6.2, 7.1 and 7.3, Tables 3 and G1. https://arxiv.org/abs/2406.13490v1

Kong, Y., Wang, S., & Wang, Y. (2024, June 19). *Probability task data* [Data set]. GitHub. https://github.com/EconCSPKU/Probability-Task-Data
