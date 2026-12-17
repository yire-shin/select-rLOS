# Validation records (UV17)

`pilot_status_UV16.csv` is the authors' historical full-pilot status; its profile step checked execution, not numerical agreement with the original intervals. The UV17 replacement subsequently ran successfully in the authors' R environment; reference values and grid diagnostics are under `reference-results/`.

The cell audits compare the archived summaries and, for baseline tables, the actual R-generated pilot LaTeX rows against the final UV17 supplementary material (source TeX). The baseline file also checks best and second-best distinct displayed rank formatting. MCSE uses the binomial standard-error formula and the documented rate-specific denominator. Scenario-specific checks cover six sensitivity tables and two median/mode tables. All 3,024 audited cells match. These checks are not independent reruns of the Monte Carlo simulations. They do not test every additional aggregate or timing table, or pixel-level graphics identity.
