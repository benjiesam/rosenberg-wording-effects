# Wording effects in the Rosenberg Self-Esteem Scale

Is the Rosenberg Self-Esteem Scale (RSES) one scale or two? Five of its ten items are worded positively ("I feel that I have a number of good qualities") and five negatively ("At times I think I am no good at all"). A long line of research, starting with Marsh (1996), asks whether the negatively worded items measure something besides self-esteem: a response style triggered by the wording itself. If they do, the usual practice of reverse-scoring and summing all ten items mixes trait and method.

This project tests that question on 46,546 online responses, then asks two follow-up questions a test user would care about: how precisely the scale measures people at different levels of self-esteem, and whether it measures the same thing for men and women and for younger and older respondents.

All analysis is in R and is reproduced by one script.

## Main findings

**1. The negatively worded items share variance that self-esteem does not explain.** Treating the items as ordinal (polychoric correlations, WLSMV estimation), I compared four models:

| Model | CFI | RMSEA | SRMR |
|---|---|---|---|
| M1 one factor | .949 | .167 | .061 |
| M2 two correlated factors (positive, negative) | .969 | .132 | .042 |
| M3 general factor + negative-wording method factor | **.976** | **.123** | **.035** |
| M4 general factor + positive-wording method factor | .971 | .136 | .037 |

A method factor on the negative items fits better than one on the positive items, which agrees with most of the published literature. In M3, the method loadings are largest for Q9 ("I certainly feel useless at times", .61) and Q10 ("At times I think I am no good at all", .57). These are the two items that also share the phrase "at times". The other three negative items load about .3.

![Loadings](outputs/figures/fig2_loadings.png)

**2. The method factor is real but small next to the general factor.** The general factor accounts for 86% of the common variance (explained common variance, ECV = .857), and omega hierarchical is .88. Within the negative items alone, about 29% of the common variance is method. The positive and negative factors in M2 correlate .84, so the scale is not two different constructs. Summing all ten items still gives a score dominated by self-esteem, but the negative items carry a measurable extra component that a one-factor model folds into "self-esteem".

**3. Careless or acquiescent responders do not explain it away.** 1,787 respondents (3.8%) agreed, on average, with both the positive and the unreversed negative statements, a pattern no single person's self-view can produce. Removing them shrinks the method loadings (Q3 from .31 to .24, Q9 from .61 to .57) and improves the one-factor fit (CFI .949 to .960), but the method factor remains.

**4. The model that fits best still fits imperfectly, and the residuals say why.** RMSEA of .12 is poor by any convention, so I report where the misfit sits rather than hide it. The largest residual correlations are not about wording at all. The positive items split into two clusters: worth, good qualities and competence (Q1, Q2, Q4) against positive attitude and satisfaction (Q6, Q7). Items correlate more within each cluster than the model expects and less across them. This matches the distinction between self-competence and self-liking proposed by Tafarodi and Swann (1995). A fuller model would add that structure. I have left it as a documented next step rather than tune the model to this sample.

**5. As an IRT instrument, the scale is precise for most people but has a ceiling.** Converting the one-factor ordinal model to a graded response model gives discriminations (logistic metric) from 1.28 (Q8) to 2.87 (Q10). Conditional reliability is at least .80 between θ = −2.47 and θ = 2.08, which covers 96.8% of respondents. The remaining 2.6% gave the most positive answer on every item, and the test cannot tell them apart. The scale cannot distinguish high self-esteem from very high self-esteem.

![Test information](outputs/figures/fig3_test_information.png)

**6. Group comparisons are defensible, with one caveat.** Using the Wu and Estabrook (2016) sequence for ordinal items (configural, then equal thresholds, loadings, intercepts and residual variances), no step lowered CFI by more than .010 or raised RMSEA by more than .015 (Chen, 2007), for either gender or age group. Holding thresholds, loadings and intercepts equal:

| Comparison | Self-esteem (G) | Wording factor (NegM) |
|---|---|---|
| Women minus men | −0.24 SD (SE .010) | −0.03 SD (SE .012) |
| Age 25 and over minus under 25 | +0.35 SD (SE .010) | +0.25 SD (SE .013) |

Women score lower on self-esteem but do not differ on the wording factor. Older respondents score higher on both. They reject the negatively worded statements more firmly than their general self-esteem alone predicts.

The caveat: the scaled chi-square difference test for the intercept step is large (1,064 on 8 df for gender, 1,563 on 8 df for age), even though CFI barely moves. With 45,000 respondents, the chi-square test flags trivial differences. But this is the step where a few items behaving differently across groups would show up. That matters most for the age difference on the wording factor, which partial intercept non-invariance could inflate. Item-level score tests would be the next check.

## Data

Responses to the online version of the RSES collected by Open Psychometrics, distributed on Kaggle as [Rosenberg Self-Esteem Scale Responses](https://www.kaggle.com/datasets/lucasgreenwell/rosenberg-self-esteem-scale-responses) under the Open Database License (ODbL 1.0). The raw file and codebook are included unchanged in `data/raw/`.

Cleaning (`R/01_clean.R`):

| Step | n |
|---|---|
| Rows in raw file | 47,974 |
| Answered all ten items | 46,546 |
| with gender recorded as male or female (invariance by gender) | 45,602 |
| with a plausible age, 13 to 90 (invariance by age) | 45,575 |

The codebook lists gender as "1=male, 3=female, 3=other", which is a typo. The data contain codes 1, 2 and 3, and 2 is the largest group, so I read 2 as female. Age was typed freely, so values outside 13 to 90 are treated as missing.

This is a volunteer online sample, mostly from the US, UK, Canada and Australia. The findings describe how the scale behaves in that population, not in a representative one.

## Methods

* **Ordinal factor models** (`R/03_cfa_wording.R`): lavaan, WLSMV, factors standardised. Method factors are orthogonal to the general factor. Bifactor indices (ECV, omega, omega hierarchical) follow Rodriguez, Reise and Haviland (2016) and are computed from the standardised loadings on the latent response scale.
* **Graded response model** (`R/04_grm.R`): parameters converted from the one-factor ordinal model using a = λ / √(1 − λ²) and b = τ / λ. Item and test information are computed directly from the normal-ogive graded response model. I did this conversion by hand instead of fitting the model in `mirt`, which was not available in my build environment. The two approaches give the same normal-ogive model; `mirt` would use full-information maximum likelihood rather than limited-information WLSMV.
* **Measurement invariance** (`R/05_invariance.R`): semTools `measEq.syntax()` with Wu and Estabrook (2016) identification and theta parameterisation. `measEq.syntax()` will not free the mean of a factor whose indicators all cross-load, but the wording factor's mean is identified here. The positive items load only on G, which fixes G's mean, and the equal intercepts of the negative items then fix the wording factor's mean. The script frees it explicitly and checks that it has done so.

One quirk is worth knowing about. Robust CFI and RMSEA sometimes improve when equality constraints are added, as they do in the invariance table. This is a known property of scaled fit statistics under WLSMV, not evidence that the constrained model is better. It is one reason I report the chi-square differences too.

## Reproducing

```r
install.packages(c("lavaan", "semTools", "psych", "ggplot2"))
```

```
Rscript run_all.R
```

The full run takes about five minutes. Built and tested with R 4.3.3, lavaan 0.6.17, semTools 0.5.6, psych 2.4.1 and ggplot2 3.4.4. `outputs/sessionInfo.txt` records the exact environment.

```
run_all.R                 runs everything in order
R/01_clean.R              sample flow, reverse-keying, grouping variables
R/02_descriptives.R       item statistics, polychoric correlations, alpha
R/03_cfa_wording.R        competing wording models, bifactor indices, sensitivity, residuals
R/04_grm.R                graded response model parameters and information
R/05_invariance.R         invariance by gender and age, latent mean differences
outputs/tables/           every number quoted above, as CSV
outputs/figures/          the three figures
```

![Polychoric correlations](outputs/figures/fig1_polychoric_heatmap.png)

## References

Chen, F. F. (2007). Sensitivity of goodness of fit indexes to lack of measurement invariance. *Structural Equation Modeling, 14*(3), 464–504.

Marsh, H. W. (1996). Positive and negative global self-esteem: A substantively meaningful distinction or artifactors? *Journal of Personality and Social Psychology, 70*(4), 810–819.

Rodriguez, A., Reise, S. P., & Haviland, M. G. (2016). Evaluating bifactor models: Calculating and interpreting statistical indices. *Psychological Methods, 21*(2), 137–150.

Rosenberg, M. (1965). *Society and the adolescent self-image.* Princeton University Press.

Tafarodi, R. W., & Swann, W. B. (1995). Self-liking and self-competence as dimensions of global self-esteem: Initial validation of a measure. *Journal of Personality Assessment, 65*(2), 322–342.

Wu, H., & Estabrook, R. (2016). Identification of confirmatory factor analysis models of different levels of invariance for ordered categorical outcomes. *Psychometrika, 81*(4), 1014–1045.

## Licence

Code: MIT (see `LICENSE`). Data: Open Database License (ODbL 1.0), from Open Psychometrics via Kaggle; the raw files in `data/raw/` are redistributed unchanged under that licence.

## AI use

I used AI coding tools (Claude, by Anthropic) to write much of the R code and this README, and I checked each result against the data myself.
