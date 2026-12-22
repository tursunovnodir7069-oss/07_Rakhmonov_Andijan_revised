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
  survey_counts.csv   aggregated answer counts of the passenger survey (n = 209) and the 2018 shares; both are
                      tabulated in N. Y. Abdimusinov, M.S. thesis, Tashkent State Transport Univ., 2026, Sect. 3.3, Fig. 3.6.
                      Only aggregated counts are included, not individual responses
  p07_survey.py       Sect. 3.2 and Table 1: Wilson intervals, chi-square goodness of fit vs 2018 (chi2(3) = 46.9, w = 0.47),
                      residuals, two-sample thresholds (28 and 79 respondents with fractional counts);
                      Sect. 2.2 and 3.2: interval-censored lognormal fit (mu = 2.93, sigma = 0.38, mean 20.2 min,
                      bootstrap 95% CI 19.1-21.5, 2,000 replications), midpoint means 20.7 / 17.4 min (open class >30 min
                      taken as 37.5 min), boundary variants (19.6-20.8 min, differences
                      2.3-3.1 min, normalised left-truncated likelihood 20.2 vs 17.2 min);
                      Sect. 3.4: Eq. (5) inversion (20.2 / 38.8 min) and Monte Carlo scenario of Eq. (6)
                      (implied headway 23.4 min with 10,000 draws, 23.5 min with 1,000,000, saving 7.9 min = 39%, 48.4 thousand passenger-hours/day, rho 0.75 / 0.55,
                      fixed CV0 = 1.0/0.7/0.5/0.3 -> 48/30/16/4%)
  p07_dwell.py        Sect. 2.4 and 3.4, Table 2: dwell-time model of Eq. (7) by stop type and fare system,
                      volume scaling 0.75 / 1.25 and 1.5 effective door channels (20,000 buses per cell)
  p07_holding.py      Sect. 2.5: stochastic bus-corridor model (no control, schedule-based and headway-based holding)
  p07_final.py        Sect. 3.5 and Table 3: 30 replications per strategy and sensitivity runs; writes p07_holding_results.json
  p07_holding_results.json   output of p07_final.py
  p07_checks.py       independent checks added in version 1.1: thresholds with largest-remainder rounding (31 and 82),
                      door capacity n_d = 1, 1.5 and 2, re-implementation of the corridor with explicit rules (Sects. 2.5, 3.5),
                      limit of the holding time, scenario with CV_H from U(0.4, 0.8) (saving 23%, Sect. 3.4)
  p07_field_form_uz.xlsx     empty form (in Uzbek) for on-site headways, waiting times and dwell times
  p07_field_validation.py    prediction errors of Eqs. (5) and (7) from the completed form; odd days calibrate, even days test.
                      No field measurements have been made yet.
Rules in which the two corridor codes differ: p07_holding.py lets a bus overtake another one and passengers who arrive while
a bus is held wait for the next bus; p07_checks.py forbids overtaking and lets these passengers board at once.
p07_holding.py also starts the demand at t = 0, excludes trips beyond the last stop, boards only passengers present when the
bus arrives, and counts waits by boarding time in 2.5-6 h; p07_checks.py counts them by passenger arrival in 2.5-8.5 h.
With spare capacity this hardly matters. At 1.67 times the demand the uncontrolled mean wait is 26.6 min in p07_holding.py,
49 min in p07_checks.py, and 25.6 min in p07_checks.py with the same accounting rules (align=True).
Random seed: 2026 for all random draws (corridor replications use seeds 2026-2055; timetable runs 90000-90019).
Run:  python3 p07_survey.py ; python3 p07_dwell.py ; python3 p07_final.py ; python3 p07_checks.py
      (p07_final.py takes a few minutes)

Round-4 additions
  p07_round4.py        Sect. 3.2: exact chi-square and Fisher-Freeman-Halton tests of the 2018 sample-size thresholds (31 / 82 and 37 / 88);
                       Sect. 3.5: decomposition of the wait at 1.67 times the demand (49 / 36 / 36 / 25.6 min) and share of passengers
                       left behind (45%, 4% at base demand); Sect. 4: sampling error of the headway CV
  p07_results_round4.txt, p07_results_checks.txt   outputs of p07_round4.py and p07_checks.py
                       (results with the 3-min holding limit: block "hold<=3min" of p07_results_checks.txt)
The survey is dated 2021 following the thesis named above.
Run:  python3 p07_round4.py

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
