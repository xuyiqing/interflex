# interflex 1.4.2

1. Fixed the delta-method standard error of the average effect (`Avg.estimate`) for `logit`, `probit`, `poisson` and `nbinom` outcomes in the linear estimator, which depended on the scale of the moderator. Thanks to @soodoku (#34).

2. Fixed the same standard error in the kernel estimator with `vartype = "delta"`. It was NA for discrete outcomes and too large for linear ones. It now accounts for the correlation between the local fits and is close to the bootstrap; it can differ substantially from earlier versions. Point estimates and the bootstrap version of this standard error are unchanged.

3. With `full.moderate = TRUE` and a nonlinear `method`, the kernel average effect now uses the covariates' values; it had left them out of the covariate-moderator terms, so the estimate changed when a constant was added to a covariate.

4. The kernel estimator now works when fixed effects absorb the moderator (for example, a firm-level moderator with firm fixed effects), and its cross-validation no longer fails when a small sample leaves a fold empty.

5. The binning estimator's Wald test now works with `vcov.type = "pcse"`.

6. The lasso estimator now runs with a single design column (no covariates and `basis.type = "none"`), tolerates evaluation points its kernel step cannot fit, and drops bootstrap draws that cannot be estimated, with a warning. It also warns that `cl` and `weights` are not used.

7. With a continuous treatment, `estimator = "raw"` no longer applies the moderator's `xlim` to the treatment axis.

8. `citation("interflex")` now gives the published Cambridge Element (Liu, Liu and Xu 2026, <https://doi.org/10.1017/9781009617215>).

9. Boosting learners in the DML estimator (`model.y = "hgb"`, `model.t = "hgb"`) no longer flood the console with LightGBM's "No further splits with positive gain" warnings when no learner parameters are supplied.

10. With `vartype = "bootstrap"` (and in the lasso estimator), the uniform confidence band was too narrow with few bootstrap draws: at the default `nboots = 200` it was close to the range of the bootstrap draws. It is now the estimate plus or minus a common multiple of the bootstrap standard error, the rule already used with `vartype = "delta"`. Uniform bands differ from earlier versions; estimates, standard errors and pointwise intervals do not, except that a lasso fit with three or more treatment arms uses different random draws after the first comparison, even with the same seed.

11. `estimator = "grf"`, group effects (`gate = TRUE`): the standard errors were about nine times too small, so the confidence intervals were far too narrow. Group effects are now the averages of the forest's doubly robust scores, with their standard error, as in `grf::average_treatment_effect()`. The estimates change too: they used to be pulled toward each other.

12. `estimator = "grf"`, effect curve: the curve was computed with every covariate set to 0. It is now the average effect among units with the same value of the moderator, the definition used in the manual.

13. `inter.test(percentile = TRUE)` used percentiles of the evenly spaced evaluation grid. It now uses percentiles of the moderator, as `interflex(percentile = TRUE)` does. Results change most when the moderator is skewed. A fit saved by an earlier version has to be refitted before using this option.

14. DML group effects (`gate = TRUE`) are now in the outcome's units when `model.y` or `model.t` is a neural network or boosting (`"nn"`, `"hgb"`). They were divided by the standard deviation of the outcome.

15. `weights` now applies to the group effects of the linear estimator, which ignored it. The `dml` and `grf` estimators warn that they do not use `weights`; before, `dml` ignored it silently and `grf` stopped with an error.

16. The group effects of the linear estimator now come from the linear model. The estimates, but not their confidence intervals, came from a cross-validated lasso and changed slightly with the random seed.

17. `estimator = "dml"` now respects `treat.type = "continuous"` when the treatment has five or fewer values. With three to five values the call stopped; with two it was treated as discrete.

18. `estimator = "kernel"` with `gate = TRUE` now works when the moderator has two or three levels, and `vartype = "bootstrap"` (kernel, linear) and `"simu"` (linear) now work when it has fewer than five.

19. `estimator = "lasso"` with `gate = TRUE` no longer stops when the treatment column is named `D`.

20. Fixed the delta-method standard errors of `diff.estimate` in the kernel estimator (`vartype = "delta"`, the default). They were far too small, for linear outcomes close to zero, so differences between moderator values were nearly always reported as significant. They now account for the two local fits being compared and the observations they share, and are close to the bootstrap. The estimated differences, the effect curve and `vartype = "bootstrap"` are unchanged. Thanks to @tomo3141592653 (#39).

21. The kernel estimator with `vartype = "delta"` now reports standard errors for a continuous treatment with `logit`, `probit`, `poisson` and `nbinom` outcomes; the effect curve, the differences and the predicted outcomes had NA. With a binary or multi-arm treatment, only the predicted outcomes had NA. Estimates and `vartype = "bootstrap"` are unchanged.

22. The kernel estimator now works when `IV` and `FE` are used together, which stopped with "object 'excluded.iv' not found". As in the kernel without fixed effects, the local regression includes the moderator, and the instruments are interacted with it.

23. With `IV` and no `FE`, the kernel estimator's standard errors and intervals for the effect curve and predicted outcomes (`vartype = "delta"`) now use the robust variance, as the differences and the average effect already did. They used a variance that treats the kernel weights as error variances and assumes equal error variance, and were usually too small. Estimates are unchanged.

24. With `FE` and no `IV`, the kernel estimator's confidence intervals (`vartype = "delta"`) now use the residual degrees of freedom. They used the number of estimated coefficients, so the intervals were too wide, mostly with few groups. Estimates and standard errors are unchanged.

25. Clusters are no longer ignored silently in the linear, binning and kernel estimators. `cl` without `vcov.type` now gives clustered standard errors; before, it had no effect with `vartype = "delta"` or `"simu"`. Calls that pass only `cl` therefore report different, usually larger, standard errors. An explicit `vcov.type` is still followed, so `vcov.type = "robust"` gives the earlier results. Estimates, `vartype = "bootstrap"` curves and calls without `cl` are unchanged. Thanks to @tomo3141592653 (#42).

26. With `vartype = "delta"`, the kernel estimator now clusters its standard errors (curve, predicted values, differences and average effect) when `vcov.type = "cluster"`; it ignored the option. It warns that `"homoscedastic"` and `"pcse"` are not supported and that its standard errors are then robust.

27. With clustered standard errors, the binning estimator's Wald test with fixed effects and the bootstrap for the linear estimator's group effects (`gate = TRUE`) now use the clusters too.

28. The kernel estimator's standard errors of the differences and of the average effect are no longer NA when a fixed effect has a level with a single observation (`vartype = "delta"`).

29. A treatment stored as text or as a factor no longer stops `interflex()` in samples of about 1,000 observations or more.

30. The binning estimator's Wald test with fixed effects now follows `vcov.type`. It used the classical variance whatever the option said, so its p-values change with the default robust standard errors, also in calls without `cl`. Estimates and standard errors do not change.

# interflex 1.4.1

CRAN v1.4.1, released 2026-09-20.

1. Fixed the kernel estimator's adaptive bandwidth: the normalizer is now the geometric mean of the moderator's density at the observations (Abramson's rule) instead of over the whole density grid, fixing "subscript out of bounds" and "$ operator is invalid" errors on moderators with gaps or long tails.

2. With a fixed `bw`, kernel windows are now wider than in 1.4.0 (typically 1.5-3x on well-behaved moderators); results under the default cross-validated `bw` change little.

3. Kernel local fits that are unidentified, fail, or have no usable kernel weights are now dropped with a warning, or the call stops with a clear "Inappropriate bandwidth" error, instead of being filled with zeros or crashing; cross-validation can no longer silently return `bw = -Inf`; an invalid `bw` is now rejected with an error.

4. `interflex()` no longer sets the global option `interflex.uniform_ci_warned`.

5. `inter.test()` now documents its return value.

6. `interflex()` gains `bw.select`, `bw.se.mult` and `bw.ess.min`, which expose the bandwidth selection rules of the kernel estimator (`"cv.min"`, the default; `"cv.1se"`; `"cv.1se.ess"`; `"ess"`) and pass them, together with `bw`, through to the kernel smoothing step of the lasso estimator with a continuous treatment. Use `bw.select = "cv.1se"` when cross-validation cannot separate the candidate bandwidths.

7. `citation("interflex")` now lists the methods paper (Hainmueller, Mummolo and Xu 2019), the practical guide to the modern estimators (Liu, Liu and Xu, arXiv:2504.01355, forthcoming as a Cambridge Element), and the package.

# interflex 1.4.0

1. **GATE support across estimators**: `gate = TRUE` now works with `linear`, `lasso`, `dml`, and `grf` estimators. When the moderator `X` is discrete, setting `gate = TRUE` estimates Group Average Treatment Effects (GATE) within each level of `X`. Use `plot(out, by.group = TRUE)` to visualize GATE with separate point estimates and confidence intervals per group.

2. **Unified `g.est` output**: All estimators with `gate = TRUE` produce a unified `$g.est` field. The DML-specific `$g.est.dml` is retained as a deprecated alias for backward compatibility.

3. **Auto-trim `xlim`**: When `xlim` is not specified and `X` is continuous, the plot automatically clips tails where the data is too sparse to support reliable CME estimation. Tails are only clipped if they have fewer than 10 observations or lack treatment variation. Users can always override with an explicit `xlim`.

4. **Default y-axis labels**: Changed from "Marginal Effect of D on Y" to "CME of D on Y" (smooth curves) or "GATE of D on Y" (group-level plots with `by.group = TRUE`).

5. **New datasets**: Added `app_adiguzel2023`, `app_bb2024`, and `app_et2023` to the package data.

6. **Parallel computing**: Switched from `%dopar%` to `%dorng%` (via the `doRNG` package) for reproducible parallel random number generation. The "Parallel computing" message now only prints when parallel is actually used.

7. **Quarto book**: Restructured user manual with numbered chapters, separated computation from figure chunks, and added sections on GATE estimation.

8. **ggplot2 compatibility**: Fixed deprecated `size` → `linewidth`, `guides(colour = FALSE)` → `guides(colour = "none")`, and removed `aes_string()` usage.

# interflex 1.3.5

1. Introduce the Lasso estimators.

2. Bug fixes and improvements.

# interflex 1.3.1-1.3.2

1. Introduce the DML estimators

2. Fix bugs

# interflex 1.3.0

1. Add support for DML estimators.

2. Replace `fastplm` with `fixest` for estimating fixed effects models

3. Add analytical standard errors for the kernel estimator. 

# interflex 1.2.1

1. Allows users to conduct linear, binning and kernel estimation using glm functions including logit, probit, poisson and negative binomial model. 

2. Incorporate more flexible methods for uncertainty estimation, including simulation, delta method, and bootstrap.

3. Because the estimated marginal effects/treatment effects in glm rely on the value of covariates **Z**, we now add an option `Z.ref`, by which users can pass in the values of covariates as what they want. The mean of each covariate in the data will be set as the default value of `Z.ref`.

4. Incorporate the estimation of average treatment effects(if **D** is discrete) or average marginal effects(if **D** is continuous) of all observations.

5. When the outcome takes binary values (0 and 1), the program supports four criteria in cross-validation for the kernel method, including Mean Squared Error(MSE), Mean Absolute Error(MAE), Cross Entropy and Area Under the Curve(AUC). 

6. For the binning estimator, the program allows likelihood ratio test(lr-test) and wald test, providing a double insurance for verifying the linear interaction effect (LIE) assumption.

7. For all three estimators, the program allows a more flexible fully moderated model. When the option `full.moderate` is set to **TRUE**, all covariaes will interact with the moderater variable **X** in the same way as the treatment variable **D** does.


# interflex 1.1.1

1. Add a function **inter.test** to test the difference in treatment effects at two or three specific values in the moderator after the estimation.

# interflex 1.1.0

1. Accommodate discrete treatments variables (>2 treatment arms) interacting with continuous moderators; users can decide whether to draw the multiple marginal effects in one plot or in several by specifying the `pool` option.

2. Incorporate adaptive bandwidth search in cross validation; optimize cross-validation when  fixed effects are present.

3. Add an umbrella function **interflex** (S3 method) to incorporate the functionalities of both **inter.binning** and **inter.kernel** while **inter.binning** and **inter.kernel** are deprecated (for usage, see [old User's Guide](https://yiqingxu.org/packages/interflex/RGuide_1.0.9.html)).

4. Add a **predict** function, which allows users estimate and plot the expected value of Y given the values of the treatment, moderators, and controls. 

5. Allow users to test the difference in treatment effects at three different values in the moderate using the `diff.values` option

---

### Note:

Starting from v.1.1.0, we incorporate the interation terms between the moderator `X` and all covariates `Z` in our models to reduce biases induced by their correlations ([Blackwell and Olson 2019](https://www.mattblackwell.org/research/lasso-inters/)). Though not recommended, users can turn off this option by setting `full.moderate = FALSE`. In [22 published papers](https://yiqingxu.org/packages/interflex/SI_update.pdf) that we look into, we find the differences between the original model and the fully moderated model to be small. 

*Reference:* Matthew Blackwell and Michael Olson (2019). "Reducing Model Misspecification and Bias in the Estimation of Interactions." Mimeo, Harvard University.
