# Modified EII v3: Extended Framework, Derivations and Verification

This repository provides a reproducible verification and extension suite for the **Modified EII v3** framework, based on the report *"Modified EII v3: Extended Framework, Derivations and Verification"* (Nov 27, 2026).


      modified-eii-v3-verification/
             ├── README.md
             ├── LICENSE
             ├── requirements.txt
             ├── .gitignore
             ├── docs/
             │   └──       Modified_EII_v3_Extended_Framework_Derivations_and_Verification.pdf
             ├── src/
             │   ├── __init__.py
             │   ├── listing2_baseline.py
             │   ├── extended_framework.py
             │   ├── theorems_and_checks.py
             │   ├── optimizations.py
             │   ├── extensions.py
             │   └── monte_carlo_attribution.py
             └── scripts/
                  ├── run_all_verifications.py
                  └── run_monte_carlo.py


## Scope & Key Findings

The underlying index mathematics and Listing 2 baseline implementations reproduce accurately and achieve global optima for the stated illustrative parameters. However, verification identifies structural limitations when applied without calibration or common reference definitions:

- **Theorems 1–6 & 7–10:** Verified algebraic and geometric-mean properties, including **Theorem 7** (circularity), 
**Theorem 8** (non-identifiability of $E$ and $S$ when $\tau_{\text{base}}/\tau_{\text{new}}$ is constant), **Theorem 9** (log-linear degeneracy / vertex optima under weighted sums), and 
**Proposition 10** (size neutrality when $w_E + w_S = 0.5$).
- **Area-Bound Sensitivity Fix:** The original printed sweep does not pass `a_max` into the optimisers; exposing `a_min`, `a_max`, and `r_min` restores genuine bound sensitivity while matching baseline optima to six decimal places.
- **Pareto & $\varepsilon$-Constraint Frontiers:** Weighted-sum sweeps collapse onto vertices/kinks, whereas $\varepsilon$-constraint sweeps expose interior trade-offs (e.g., Wind $r_E$ vs. $r_M$ across $A \in [64.13, 140]\text{ m}^2$).
- **Loss–Mass Coupling:** Introducing a loss-limited active mass fraction $f > 0$ yields an interior optimal loss ratio $R^* > 0.03$ driven by physical trade-offs rather than bound pinning.
- **Cross-Technology Comparison:** Invalid without a shared reference state and harmonised definitions (e.g., footprint definitions differ substantially across PV, Wind, and Hydro).
- **Empirical Status:** Parameters in the illustrative runs are uncalibrated; validation against measured plant data remains future work.

## Environment & Reproducibility

- **Python:** `3.13.18`
- **NumPy:** `2.5.3`
- **SciPy:** `1.18.1`
- **Seeds:** Listing 2 (`401–404`), extended multi-start (`400`), weight draws (`11`), correlated Monte Carlo (`20261125`).

## Quickstart

```bash
git clone [https://github.com/](https://github.com/)<your-username>/modified-eii-v3-verification.git
cd modified-eii-v3-verification
pip install -r requirements.txt
python scripts/run_all_verifications.py
python scripts/run_monte_lo.py
