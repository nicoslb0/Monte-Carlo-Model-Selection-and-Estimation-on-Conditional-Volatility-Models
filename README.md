# Monte-Carlo-Model-Selection-and-Estimation-on-Conditional-Volatility-Models

A comprehensive econometric study of conditional volatility models, progressing from simulation and maximum likelihood estimation through risk forecasting and multivariate portfolio applications.

Overview
This project explores the estimation, comparison, and application of GARCH-family volatility models using both simulated and real financial data. It covers the full workflow of conditional volatility modeling — from generating a known data-generating process, to estimating it via maximum likelihood, to using the fitted models for practical Value-at-Risk (VaR) forecasting and multi-asset portfolio risk management.

Methodology
Task 1 — Simulation of AR(1)-GARCH(1,1)
Simulates 6,000 observations from a known AR(1) mean process with GARCH(1,1) conditional variance dynamics and standard normal innovations, plotting both the generated series and its conditional variance path.

Task 2 — Maximum Likelihood Estimation (MLE)
Derives and computes the likelihood function for an AR(1)-GARCH(1,1) model with normal errors, estimates parameters via MLE, and extracts the Hessian matrix to compute standard errors. Estimated parameters and conditional variances are compared against their known true values.

Task 3 — Value-at-Risk (VaR) Computation
Computes one-period-ahead VaR at the 99% confidence level using the estimated model.

Task 4 — Model Comparisons
Extends estimation to asymmetric volatility specifications — EGARCH and GJR-GARCH(1,1) — comparing estimated parameters and conditional variances against the true values and against each other.

Task 5 — Model Selection for VaR
Uses information criteria (AIC/BIC) to select the best-performing volatility specification, comparing GARCH against EGARCH models.

Task 6 — Early Stopping for VaR Prediction
Applies an early-stopping algorithm to VaR prediction under AR(1)-GARCH and AR(1)-EGARCH specifications, comparing results against standard MLE-based forecasts.

Task 7 — Skewed-t Distribution
Repeats the MLE estimation exercise assuming skewed-t distributed errors instead of normal errors, extending the parameter vector with two additional shape parameters initialized at values consistent with the normal distribution.

Task 8 — Dynamic Conditional Correlation (DCC) Model
Selects five real assets (minimum 500 observations each, spanning January 2019–December 2021 to capture both calm and highly volatile market regimes), estimates a DCC variance-covariance matrix, and computes the time-varying minimum-variance portfolio, comparing it against a static full-sample covariance approach.

Task 9 — Large Covariance Model Selection
Uses backtesting to select between the DCC and full-sample covariance estimates for the purpose of constructing a risk-minimizing portfolio.

Tools & Techniques
Volatility models: GARCH(1,1), EGARCH, GJR-GARCH, DCC-GARCH

Estimation: Maximum Likelihood Estimation, Hessian-based standard errors, skewed-t likelihood optimization

Risk metrics: Value-at-Risk (99% confidence), minimum-variance portfolio construction

Model selection: Information criteria (AIC/BIC), backtesting, early stopping

Key Questions Addressed
How accurately does MLE recover the true parameters and conditional variance path of a known AR(1)-GARCH process?

Do asymmetric volatility models (EGARCH, GJR-GARCH) better capture volatility dynamics than symmetric GARCH?

How does relaxing the normality assumption (via a skewed-t distribution) affect estimation results?

Does a time-varying DCC covariance structure produce meaningfully different portfolio allocations than a static full-sample estimate?

Which volatility and covariance modeling approach is best suited for real-world risk management and portfolio construction?
