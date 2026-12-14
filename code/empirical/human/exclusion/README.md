# One convention reproduces 44 exclusions

Table 3 of Kong, Wang and Wang (2024) reports 44 excluded prediction pairs and gives opposite certainties as an example. Its note leaves open how to count equal certainties and repeated pairings. We can recover the number 44 from the public file under the following convention. The match alone cannot establish which convention the authors used.

At a fixed prior, pair two distinct participants' cases. Count each assignment once, including when the two channels coincide. Exclude the entire assignment if any of its four colour combinations gives **two endpoint reports**. The unsimplified average-prior formula is undefined at all four corners. Our main analysis instead uses the common report at matching certainties and 0.5 at opposite certainties.

| Type of endpoint pair | Colour combinations | Excluded assignments |
|---|---:|---:|
| Opposite | 32 | 23 |
| Matching | 22 | 21 |
| Either | 54 | 44 |

No assignment has both types. The 44 exclusions affect 39 designs and leave all 29,889 designs represented. Counting the 51,615 same-channel assignments once lowers the initial count from 4,212,899 to 4,161,284. One same-channel assignment meets the exclusion criterion, so counting both orders would give 45 exclusions. Under the single-count convention, 4,161,240 assignments remain. Table G1 reports 4,218,968 observations at the report-pair level. The article reports 291 completers and the public file contains 289 participant identifiers. The exclusion check leaves these discrepancies unresolved.

## Comparison with Table 3

We weight colour combinations by the design probabilities, then average equally over retained assignments within each design. Designs have equal weight in the mean. The maximum is the largest design average. At four decimals, **all 11 maxima and none of the 11 means match**. The balancing parameter is shown in the first nine rows. The final three rules are additional comparisons.

| Rule | Mean | Table 3 mean | Maximum | Table 3 maximum |
|---|---:|---:|---:|---:|
| 0.1 | 0.088413 | 0.0882 | 0.292876 | 0.2929 |
| 0.2 | 0.085528 | 0.0853 | 0.286313 | 0.2863 |
| 0.3 | 0.082546 | 0.0823 | 0.279156 | 0.2792 |
| 0.4 | 0.079490 | 0.0793 | 0.271380 | 0.2714 |
| 0.5 | 0.076396 | 0.0762 | 0.262968 | 0.2630 |
| 0.6 | 0.073321 | 0.0731 | 0.253923 | 0.2539 |
| 0.7 | 0.070357 | 0.0702 | 0.244268 | 0.2443 |
| 0.8 | 0.067640 | 0.0675 | 0.234064 | 0.2341 |
| 0.9 | 0.065385 | 0.0652 | 0.226861 | 0.2269 |
| Average prior | 0.063915 | 0.0638 | 0.220291 | 0.2203 |
| Arithmetic mean | 0.062840 | 0.0627 | 0.215496 | 0.2155 |
| Rational rule F | 0.064783 | — | 0.228805 | — |
| Geometric odds | 0.062890 | — | 0.211949 | — |
| Logit coefficient 0.5168 | 0.062987 | — | 0.213600 | — |

## Reproduce the check

Use Python 3.10 or later with NumPy. From the supplement's `human` directory, use the same unmodified [public data.txt](https://raw.githubusercontent.com/EconCSPKU/Probability-Task-Data/759b8ffe302d6b6669f9777f21c687137e99dc45/data.txt) as the primary analysis in `reconstruct.py`.

```sh
python3 -B exclusion/check_exclusions.py /path/to/data.txt > exclusion/comparison.csv
```

The standalone script checks the source SHA-256, prints counts to standard error and writes the results to standard output. It uses double precision and compares results with the published table before rounding for display. The CSV includes ten decimal places.

Kong, Y., Wang, S., & Wang, Y. (2024). *The surprising benefits of base rate neglect in robust aggregation* (Version 1) [Preprint]. arXiv. Section 7 and Tables 3 and G1. https://arxiv.org/abs/2406.13490v1

Kong, Y., Wang, S., & Wang, Y. (2024, June 19). *Probability task data* [Data set]. GitHub. https://github.com/EconCSPKU/Probability-Task-Data
