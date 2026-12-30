# CompStat

<!-- badges: start -->
[![R-CMD-check](https://github.com/mmadoliat/CompStat/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/mmadoliat/CompStat/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Teaching implementations of the methods in [MATH 4750 / MSSC 5750 Computational Statistics](https://mmadoliat.github.io/compstat-s27/) at Marquette University, Spring 2027. Version 0.0.*N* contains everything up to Lecture *N*.

## Installation

```r
# install.packages("remotes")
remotes::install_github("mmadoliat/CompStat@main")
```

The package is on the branch `main`. The branch `master` of this repository is a different thing: it contains R code that accompanies the textbook, *Statistical Computing with R* by Maria Rizzo. For the package as it was after a certain lecture, install the commit of that lecture, for example `mmadoliat/CompStat@4a21d1f` for Lecture 16; the [list of commits](https://github.com/mmadoliat/CompStat/commits/main) has one entry per lecture.

The package is written in R only. No compiler is needed.

## Functions

| Lecture | Topic | Functions |
|:-:|:--|:--|
| 1 | Introduction to Statistical Computing | `mc_prob()` |
| 2 | Probability and Statistics Review | `mc_summary()`, `markov_chain()`, `stationary()` |
| 3 | Methods of Estimation | `gamma_mom()`, `gamma_mle()`, `binom_bayes()` |
| 4 | Linear Regression | `ols()`, `vif()`, `knn_reg()` |
| 5 | Regularization in Regression | `soft_threshold()`, `ridge()`, `lasso_cd()`, `cv_lambda()` |
| 6 | Methods of Generating Random Vars. | `r_inverse()`, `r_discrete()`, `r_logarithmic()`, `accept_reject()` |
| 7 | More on Generating RV's | `r_norm_mix()`, `r_mvn()`, `r_sphere()` |
| 8 | K-means Clustering | `wcss()`, `kmeans_lloyd()` |
| 9 | Hierarchical Clustering | `hclust_simple()`, `ch_index()` |
| 10 | Visualization | `andrews_curve()`, `plot_andrews()`, `pca_svd()` |
| 11 | Monte Carlo Integration | `mc_integrate()` |
| 12 | Variance Reduction | `mc_antithetic()`, `mc_control()` |
| 13 | Importance Sampling and Var. Red. | `mc_importance()`, `mc_stratified()` |
| 14 | Monte Carlo Methods in Inference | `mc_mse()`, `mc_coverage()` |
| 15 | More on Monte Carlo Methods <br> Hypothesis Testing and Power | `mc_power()`, `count_five()` |
| 16 | Bootstrap | `boot_se()`, `boot_ci()`, `loocv()` |
| 17 | Developing an Interactive Shiny App | `run_app("geyser")`, `run_app("knn-explorer")` |
| 18 | Object Oriented Programming in R | `knnreg()` with `print()`, `summary()`, `predict()`, and `plot()` methods |
| 19 | Developing an R Package | data sets `law`, `patch`, and `iron`; the tests in `tests/testthat/` |
| 20 | Jackknife and Jackknife-after-Bootstrap | `jackknife()`, `jack_after_boot()`, `boot_lm()` |
| 21 | Density Estimation | `hist_bins()`, `kde()`, `bw_lcv()` |
| 22 | Numerical Methods in R | `log_sum_exp()`, `num_deriv()`, `var_online()` |
| 23 | More on Numerical Methods | `bisection()`, `trapezoid()`, `simpson()` |
| 24 | Optimization in R | `golden_section()`, `newton_opt()`, `grad_descent()` |
| 25 | Expectation-Maximization Algorithm | `em_normal_mix()`, `em_linkage()` |
| 26 | Programming Topics | `time_exprs()`, `sim_replicate()` |
| 27 | Deep Learning in R <br> Neural Network Fundamentals | `nn_fit()`, `nn_predict()` |
| 28 | Fully Connected Networks (FCN) | `one_hot()`, `softmax()`, `cross_entropy()`, `confusion()` |
| 29 | Convolutional Neural Nets (CNN) | `conv_size()`, `conv2d()`, `max_pool()` |

The code favors clarity over speed. For real work, use the established packages; to learn how the methods work, read `R/` (one file per lecture) and `tests/`.

## Contributing

Students of the course are welcome to improve the package through pull requests to `main`: a clearer error message, a missing test, a better example, or a faster implementation. Please run `devtools::document()`, `devtools::test()`, and `devtools::check()` first, and add a line to `NEWS.md`.
