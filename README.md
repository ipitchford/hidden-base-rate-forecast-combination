# Combining forecasts when the base rate is hidden

**An exact rule for two experts, a proof of the average-prior conjecture, and what large panels must keep**

Author: Anonymous. Text CC0-1.0; code MIT (see `LICENSE`, `LICENSE-code`).

Version 0.1.0-candidate, 14 December 2026. DOI: [10.5281/zenodo.25212704](https://doi.org/10.5281/zenodo.25212704) (all versions: [10.5281/zenodo.25212703](https://doi.org/10.5281/zenodo.25212703)). Source repository: <https://github.com/ipitchford/hidden-base-rate-forecast-combination>. This is an unrefereed research candidate.

## The question

Two forecasters each give a probability for the same yes/no event. They share a base rate (the prior), but the person combining their forecasts does not know it, and each forecaster saw private evidence independent of the other's once the outcome is fixed. How close can any combining rule get, in the worst case, to the forecast of someone who saw all the evidence? Arieli, Babichenko and Smorodinsky (PNAS 2018) proved that no rule can guarantee an expected squared gap below K = (5√5 − 11)/8 ≈ 0.02254, and conjectured that their "average-prior" rule attains K when the forecasters are identically informed (their Conjecture 3).

## What the paper shows

- **Two forecasters, any evidence.** K is the exact answer. The rule F(r) = r(r+3)/(r² + 6r + 1), with r the product of the two reported odds, attains it whether or not the forecasters are equally informed (Theorem 2, proved by hand with small exact certificates). Every minimax rule must return 1/2 on an explicit set of report pairs, and no rule linear in log-odds attains K (Propositions 4, 5).
- **The conjecture.** The average-prior rule attains K for identically informed forecasters, and more generally whenever the two forecasters lean the same way (Theorem 6). This proof is computer-assisted: two different exact certificates, each implemented twice, not formally verified. For unequally informed forecasters its exact worst case is 0.0259924 (Proposition 8).
- **Robustness.** First-order costs of rounded reports and of weak dependence between the forecasters' evidence (Theorems 9, 10).
- **Many forecasters.** The best guarantee worsens towards the trivial 1/4 with an explicit rate, and is strictly worse than K for every panel of three or more (Theorem 11, Table 4, Figure 2). For three forecasters a simple rule reaches about 0.0451 numerically (Section 6.1; not a theorem).
- **What to store.** How much of the attainable gain survives if a platform keeps only the average report, only the sum of log-odds, or two averages (Theorems 12-15, Proposition 16, Table 5).
- **A design check and human data** (Section 8, exploratory).

The paper is AI-assisted and internally checked. It has not been peer reviewed, and nothing in it is formalised in a proof assistant. See `REVIEW.md` for the checks made.

## Using the rules

`code/rules.py` (standard library only) provides the two-forecaster rule F (`pair`), the average-prior rule (`average_prior`) and a regret-scale helper:

```python
from rules import pair, average_prior
pair(0.6, 0.8)          # 54/73, about 0.740
average_prior(0.6, 0.8)  # 0.72
```

The functions in `code/panel_rules.py` are constructions used in the proofs about large panels. They are not recommended forecasting tools; read Sections 6, 7 and 9 of the paper first.

## Replaying the checks

From `code/`, with Python 3.12:

```sh
uv run --no-project --python 3.12 --with-requirements requirements.txt python3 -B run_all.py
```

or `python3 -B run_all.py` in any Python 3.12 environment with the pinned packages in `code/requirements.txt`. The runner verifies `SHA256SUMS`, runs every check single-threaded in a fresh interpreter, and compares its output with `code/logs/`. A full run took about four minutes on a laptop; `--quick` skips the four slowest scripts. Do not use `python -O`: the scripts refuse it, because their assertions carry the proofs. Appendix J of the paper lists which script checks which result.

## Third-party data

The participant-level figures in Section 8 come from the public data file of Kong, Wang and Wang (2024), retrievable at a pinned commit described in `code/empirical/human/README.md`. That file is not redistributed here; only aggregate outputs are included.

## Related Evidence Press releases

- Learning to aggregate Bayesian forecasts from track records (sample complexity): <https://doi.org/10.5281/zenodo.24532624>. That release asks how many past outcomes are needed to learn a combining rule; here there are none.
- Fixed-weight pooling of calibrated binary forecasts: <https://doi.org/10.5281/zenodo.24723255>. That release asks when a fixed-weight pool can be the exact posterior; this one asks for worst-case guarantees when the base rate is unknown.

## Release checks (0.1.0-candidate)

At release the frozen package was replayed once from a fresh extraction with the command above (CPython 3.12.11, one thread): `SHA256SUMS` matched and every check passed and matched its recorded output. Deliberately altered copies were rejected: a recorded value changed in the last digit (output comparison fails), the same change without updating `SHA256SUMS` (integrity check fails), and `python -O` (refused). Continuous integration on Linux repeats the quick mode and these controls (`.github/workflows/verify.yml`); timing lines are never compared. Details: `REPLAY_RECEIPT.md`, `ENVIRONMENT.txt`, `RESEARCH_GATES.json`. The participant-level human-data scripts were not rerun at release, because they need the third-party data file.

## Citation

Anonymous (2026). *Combining forecasts when the base rate is hidden: an exact rule for two experts, a proof of the average-prior conjecture, and what large panels must keep* (Version 0.1.0-candidate) [Research candidate]. Evidence Press. https://doi.org/10.5281/zenodo.25212704 (see also `CITATION.cff`).

## Files

- `manuscript.pdf`, `manuscript.tex` - the paper.
- `figures/` - Figures 1 and 2 and the values behind Figure 1.
- `code/` - rules, certificates, numerical checks, empirical scripts, recorded outputs.
- `REVIEW.md` - internal checks, objections and resolutions.
- `AI_INDEX.md` - a map of the package for automated readers.
- `SHA256SUMS` - checksums of every file.
- `CITATION.cff`, `.zenodo.json` - citation and archive metadata.
- `REPLAY_RECEIPT.md`, `ENVIRONMENT.txt`, `RESEARCH_GATES.json` - release replay, environment, and the prior-work and limitation records.
- `.github/workflows/verify.yml` - continuous integration.
