# Supplementary Material S1

**Paper:** Survey-Based Interval-Censored Estimation of Waiting Times and Simulation of Headway Control and Fare Collection in Andijan, Uzbekistan

**Authors:** Azimjon Rakhmonov, Shavkat Khakimov, Rustam Samatov and Marufjon Akhmedov

Submitted to the International Conference on Applied Innovations in IT (ICAIIT).

Python scripts and aggregated survey data that reproduce all numbers of Sects. 3.2-3.5: Wilson intervals and chi-square tests, interval-censored lognormal fit of waiting times with bootstrap and boundary sensitivity, Monte Carlo waiting-time scenario, dwell-time model by fare system, and a stochastic bus-corridor simulation comparing no control, schedule-based holding and headway-based holding. Fixed random seed 2026.

## Contents and how to run

The full list of files, what each one reproduces and the run commands are in [README.txt](README.txt) (also reproduced below).

```text
Supplementary Material S1
Paper:   Survey-Based Interval-Censored Estimation of Waiting Times and Simulation of Headway Control and Fare Collection in Andijan, Uzbekistan
Authors: Azimjon Rakhmonov, Shavkat Khakimov, Rustam Samatov and Marufjon Akhmedov
Submitted to the International Conference on Applied Innovations in IT (ICAIIT).

Contents and what each file reproduces
  survey_counts.csv   aggregated answer counts of the 2025 survey (n = 209) and the published 2018 shares
  p07_survey.py       Sect. 3.2 and Table 2: Wilson intervals, chi-square goodness of fit vs 2018 (chi2(3) = 46.9, w = 0.47),
                      residuals, two-sample thresholds (28 / 31 with rounding / 79 respondents);
                      Sect. 2.2 and 3.2: interval-censored lognormal fit (mu = 2.93, sigma = 0.38, mean 20.2 min,
                      bootstrap 95% CI 19.1-21.5, 2,000 replications), midpoint means 20.7 / 17.4 min (open class >30 min
                      taken as 37.5 min), boundary variants (19.6-20.8 min, differences
                      2.3-3.1 min, normalised left-truncated likelihood 20.2 vs 17.2 min);
                      Sect. 3.4: Eq. (5) inversion (20.2 / 38.8 min) and Monte Carlo scenario of Eq. (6)
                      (implied headway 23.4 min, saving 7.9 min = 39%, 48.4 thousand passenger-hours/day, rho 0.75 / 0.55,
                      fixed CV0 = 1.0/0.7/0.5/0.3 -> 48/30/16/4%)
  p07_dwell.py        Sect. 2.4 and 3.4, Table 3 and Fig. 3b: dwell-time model of Eq. (7) by stop type and fare system,
                      volume scaling 0.75 / 1.25 and 1.5 effective door channels (20,000 buses per cell)
  p07_holding.py      Sect. 2.5: stochastic bus-corridor model (no control, schedule-based and headway-based holding)
  p07_final.py        Sect. 3.5 and Table 4: 30 replications per strategy and sensitivity runs; writes p07_holding_results.json
  p07_holding_results.json   output of p07_final.py
Random seed: 2026 for all random draws (corridor replications use seeds 2026-2055; timetable runs 90000-90019).
Run:  python3 p07_survey.py ; python3 p07_dwell.py ; python3 p07_final.py   (p07_final.py takes a few minutes)

Requirements: Python 3.10 or later and the packages in requirements.txt
(tested with Python 3.13, numpy 2.5, scipy 1.18, pandas 3.0, statsmodels 0.15).
Section, table and equation numbers refer to the revised version of the paper.

License: code under the MIT License, data files under CC BY 4.0 (see LICENSE).
Please cite the paper and this record (DOI on the Zenodo page).
```

## License

Code (`*.py`) is released under the MIT License; data files (`*.csv`, `*.json`) under CC BY 4.0. See [LICENSE](LICENSE).

## How to cite

Please cite the paper and the archived version of this repository on Zenodo (DOI shown on the Zenodo record).
