# AI index: Combining forecasts when the base rate is hidden

Machine-oriented map of this package. Human readers should start with [README.md](README.md) and [the paper](manuscript.pdf).

## Claims and where they are checked

| Claim (paper numbering) | Status | Evidence |
|---|---|---|
| Theorem 2: two conditionally independent forecasters, minimax regret K = (5√5−11)/8, attained by F(r) = r(r+3)/(r²+6r+1) | proof with exact finite certificates | [verify_two.py](code/certificates/two_experts/verify_two.py), second proof [product.py](code/certificates/two_experts/product.py) |
| Proposition 4: forced output 1/2 on an explicit set; no fixed log-odds exponent is minimax | hand proof | [manuscript.tex](manuscript.tex) |
| Proposition 5: every affine log-odds rule has worst regret > 0.0225984 | exact certificate | [verify_affine.py](code/certificates/two_experts/verify_affine.py) |
| Theorem 6: average-prior rule attains K for identical forecasters (Conjecture 3 of Arieli, Babichenko and Smorodinsky 2018), and on the class b1 b2 ≥ 0 | computer-assisted, exact rational arithmetic, not formalised | [verify_average.py](code/certificates/average_prior/verify_average.py), [second/check.py](code/certificates/average_prior/second/check.py), [verify_iid.py](code/certificates/average_prior/verify_iid.py), [verify_independent.py](code/certificates/average_prior/verify_independent.py) |
| Proposition 8: unequal-forecaster maximum of the average-prior rule ≈ 0.0259923583 | computer-assisted | [verify_general_average.py](code/certificates/average_prior/verify_general_average.py) |
| Theorems 9, 10: rounding and weak dependence, first order | hand proofs; series checks | [series_checks.py](code/certificates/panels/series_checks.py) |
| Theorem 11: n forecasters, nΔ_n = M_n + O(n^{-1/2} log^5 n), nΔ_n ≤ M_n, R_n > 0.0227 for n ≥ 3 | hand proof; finite bounds by interval arithmetic | [verify_finite.py](code/certificates/panels/verify_finite.py), [separation_check.py](code/certificates/panels/separation_check.py) |
| Section 6.1: three forecasters, a product-of-odds rule has numerical worst regret ≈ 0.0451 | numerical only | [three_experts.py](code/numerics/three_experts.py) |
| Theorems 12-15, Lemma 14, Proposition 16: what summaries retain | hand proofs; exact checks of finite cases | [verify_mean.py](code/certificates/panels/verify_mean.py), [affinity_checks.py](code/certificates/panels/affinity_checks.py) |
| Section 8: design benchmark and human data | exploratory | [benchmark.py](code/empirical/bench/benchmark.py), [human/README.md](code/empirical/human/README.md) |

## Entry points

- Replay everything: [code/run_all.py](code/run_all.py) (Python 3.12, packages in [requirements.txt](code/requirements.txt)); recorded outputs in [code/logs](code/logs).
- Ready-to-use rules: [code/rules.py](code/rules.py). Large-panel proof constructions (not recommended as forecasters): [code/panel_rules.py](code/panel_rules.py).
- Figures: [figures](figures), drawn by [figures.py](code/numerics/figures.py).
- Internal checks and objections: [REVIEW.md](REVIEW.md).

## Status

AI-assisted; internally checked; not peer reviewed; not formalised in a proof assistant. Text CC0-1.0 ([LICENSE](LICENSE)); code MIT ([LICENSE-code](LICENSE-code)). Third-party participant data are not included.

## Release

- Version 0.1.0-candidate, 14 December 2026; DOI [10.5281/zenodo.25212704](https://doi.org/10.5281/zenodo.25212704); concept DOI [10.5281/zenodo.25212703](https://doi.org/10.5281/zenodo.25212703); repository <https://github.com/ipitchford/hidden-base-rate-forecast-combination>, tag `v0.1.0-candidate`.
- Citation metadata: [CITATION.cff](CITATION.cff), [.zenodo.json](.zenodo.json). Release replay: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt). Prior-work searches, sources read and limitation triage: [RESEARCH_GATES.json](RESEARCH_GATES.json). CI: [.github/workflows/verify.yml](.github/workflows/verify.yml).
- Related Evidence Press releases (different questions): [10.5281/zenodo.24532624](https://doi.org/10.5281/zenodo.24532624) (learning an aggregator from track records), [10.5281/zenodo.24723255](https://doi.org/10.5281/zenodo.24723255) (fixed-weight pooling).
- Scope reminder: Section 6.1 (three forecasters, about 0.0451 against the certified lower bound 0.0231) is a numerical bracket, not a theorem. The participant-level Section 8 figures need a third-party data file that is not shipped and were not regenerated at release.
