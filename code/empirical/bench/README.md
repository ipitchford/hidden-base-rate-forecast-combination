# An offline check on a published forecast design

Run `python3 benchmark.py` in this directory with Python 3.10 or later, using the standard library. The program recreates all three CSVs and checks every displayed digit. A run with Python 3.12 took about 10 seconds. No downloads or random draws enter the calculation.

## What the check measures

Kong, Wang and Wang (2024, §§7.1 and 7.3) elicited probabilities in a two-box experiment. The design specifies the chance of selecting the left box and the two chances of observing a red ball, conditional on which box was chosen. The authors paired cases with a common prior and computed performance for participants' reports and for the Bayesian probabilities the design implies. This check reconstructs the latter arm only. It uses no participant records. The table of design results carries no information about human compliance with the Bayesian model.

Each of the three probabilities varies over 0.1, 0.2, …, 0.9. At each prior there are 81 channels. Unordered pairs with repetition give 9 × 81 × 82 / 2 = 29,889 structures. This reconstruction agrees with the authors' reported count and all 22 averages and maxima in the first two rows of Table G1 to four decimal places. The paper's exclusion of 44 human prediction pairs concerns extreme submitted reports. All model reports here fall strictly between 0 and 1. All 29,889 designs contribute.

For an individual structure let the prior be k/10. The first channel has red probabilities a/10 and b/10 in states 1 and 0 respectively. The second has c/10 and d/10. For a blue signal, replace each corresponding numerator j by 10−j. Conditional independence then gives the four signal pairs their probabilities. For each pair write u = kac, v = (10−k)bd and w = u+v after the replacements. The signal pair has probability w/1000, the omniscient posterior is u/w, and the experts report

    x = ka / [ka + (10−k)b]
    y = kc / [kc + (10−k)d].

For each rule g, sum (w/1000)(g(x,y)−u/w)² over all four pairs. The result equals excess expected squared error relative to the omniscient forecast for the binary indicator of state 1. It uses a single squared error, without doubling it for a two-component probability vector. The mean gives each design equal weight. The maximum ranges only over this finite design. Neither quantity estimates the frequency of such structures in practice.

## Methods and results

Let t = (x+y)/2, o(p) = p/(1−p) and m = o(x)o(y). The table gives output odds, except where the probability itself is displayed. The means and maxima below use all 29,889 structures.

| CSV rule | Definition | Mean | Maximum |
|---|---|---:|---:|
| F | odds m(m+3)/(3m+1) | 0.007776 | 0.018906 |
| arithmetic | probability t | 0.009106 | 0.040000 |
| average_prior | odds m/o(t) | 0.007561 | 0.020991 |
| geometric_odds | odds √m | 0.007979 | 0.022625 |
| logit_5168 | odds m^(323/625) | 0.007705 | 0.021390 |
| KWW_9 | odds m/o(t)^(4/5) | 0.007332 | 0.022147 |

The full file includes all nine base-rate balancing choices KWW_i with parameter i/10 from Kong et al. §6.2, odds m o(t)^(1−i/5). The logit coefficient 0.5168 comes from Chen et al. (2026, Definition 3.1 and Proposition 3.5, known binary outcomes). The geometric mean of odds has coefficient 0.5. Arieli et al. (2018) use the average report as a proxy for the common prior in the average-prior rule.

Among the 14 rules tested, F has the smallest maximum. The ninth balancing rule has the smallest mean. Restricting to the 23,652 structures in which both channels are informative reverses a close comparison. The mean of F is then 0.008304 against 0.008327 for average-prior. Under equal weights on all designs, average-prior has the lower mean. The choice of a distribution over channels therefore matters.

When both reports are 0.70, F gives 0.726209. If both reports simply repeat an uninformative prior of 0.70, the correct answer is 0.70. The arithmetic, geometric odds and average-prior rules preserve it exactly. For reports of 0.90 and 0.20, F gives 0.603834 against 0.550000 for arithmetic averaging and 0.648000 for average-prior. These illustrate the rules without presuming an outcome.

## Files and sensitivity checks

- `summary.csv` gives mean and maximum regret plus a row attaining the displayed maximum to 12 decimal places. The five final columns give k, a, b, c, d in tenths. A tie at the displayed resolution does not imply a unique maximiser.
- `same_channel` uses the 729 diagonal entries. `different_channels` uses the other 29,160 labelled pairs. Some distinct channels induce the same posterior law under a colour swap or because neither signal is informative. The row labels refer to channel parameters.
- `both_informative` requires a ≠ b and c ≠ d. `ordered` weights each off-diagonal entry twice and each diagonal entry once, giving 59,049 designs when order counts.
- `G1-check.csv` checks the first two rows of Table G1 in the cited arXiv version. Human-response columns fall outside the calculation.
- `examples.csv` gives illustrative forecasts. The entries are deterministic evaluations, separate from the grid averages.

The code checks that probabilities sum to one and recover the stated prior. It verifies the joint posterior separately by the odds identity. Rational forecasts use integer floor and ceiling bounds. For a forecast with odds (A/B)^(1/n), the routine bounds its probability between two consecutive multiples of 10^−22 or evaluates it exactly. Decimal arithmetic only proposes the bracket. Exact comparison of B j^n and A(10^22−j)^n certifies the endpoints. The code propagates bounds through weighted squared errors, checking whether the target lies between the endpoints. It finally verifies that both ends of each mean, maximum or example interval round identically at the precision printed.

## Sources

Arieli, I., Babichenko, Y., & Smorodinsky, R. (2018). Robust forecast aggregation. *Proceedings of the National Academy of Sciences, 115*(52), E12135–E12143. https://doi.org/10.1073/pnas.1813934115

Chen, Z., Peng, C., & Tang, W. (2026). *Prior-agnostic robust forecast aggregation* [Preprint]. arXiv. https://arxiv.org/abs/2604.24517

Kong, Y., Wang, S., & Wang, Y. (2024). *The surprising benefits of base rate neglect in robust aggregation* (Version 1) [Preprint]. arXiv. https://arxiv.org/abs/2406.13490v1
