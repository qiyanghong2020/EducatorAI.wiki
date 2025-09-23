Here is a Methods subsection, written in NEJM style, aligned with your study and the latest analyses of the self-perception outcomes.

---

### Methods

#### Study Design and Oversight

We conducted a five-period, five-sequence crossover study using a 5×5 Latin-square allocation. Five fixed nurse teams (4 nurses per team; total n=20) rotated across five intervention conditions (A–E) over five consecutive periods. Each nurse therefore contributed repeated measurements across all conditions. The nurse was the clustering unit, and period effects were controlled in all models. The protocol prespecified outcomes, contrasts, and the multiplicity-control strategy before analysis.

#### Intervention Conditions

All intervention arms used AI to directly answer patient questions in real time; the content delivered by AI was harmonized across arms and tailored to the patient’s question. Arms differed only by presentation medium and whether an explicit “guidance/strategy layer” was available:

* **A (control):** usual practice without AI support.
* **B (Screen, No Strategy):** AI answers presented on a workstation/tablet screen as structured answer cards; no proactive guidance layer.
* **C (Screen, Strategy):** same AI answers as in B, plus on-screen strategy/keyword suggestions to trigger optional follow-ups (e.g., risk-communication checklist, teach-back prompts).
* **D (Wearable, No Strategy):** the same structured AI answers as in B delivered on a head-mounted display with voice/button navigation; no guidance layer.
* **E (Wearable, Strategy):** the same as D with the addition of voice-triggered strategy/keyword suggestions.

#### Outcomes

At the end of each period, nurses completed single-item Likert scales (1 to 5, higher scores indicate more of the construct): **perceived work efficiency**, **overall satisfaction**, and **willingness to continue use**. These outcomes were prespecified as ordinal. Demographic and contextual covariates (seniority/years in practice, shift, ward, and a patient-complexity index averaged over the period) were collected where available.

#### Statistical Analysis

For each outcome, we fit proportional-odds cumulative-logit models with **group (A–E)** and **period (categorical)** as fixed effects and **nurse-level clustering** for variance estimation. We report **odds ratios (ORs)** for being in a higher Likert category together with **95% confidence intervals (CIs)** and **two-sided P values**. Primary contrasts compared each intervention with control (B, C, D, and E vs. A). Prespecified pairwise contrasts among interventions assessed medium- and strategy-layer effects (e.g., **C vs. B** and **D vs. E**). The proportional-odds assumption was evaluated by inspection of category-specific residuals and score tests; results were unchanged in sensitivity analyses using random-intercept mixed models.

Multiplicity was controlled **within each outcome family** using the **Benjamini–Hochberg procedure** at a false-discovery rate (FDR) of 5%; adjusted P values are provided in the Supplementary Appendix, and the inferences in the main text were based on ORs, 95% CIs, and unadjusted P values. Missing data were handled by complete-case analysis when <5%; for ≥5% missingness, we used multiple imputation by chained equations (approximately 20 imputations) with Rubin’s rules for combination. All tests were two-sided with α=0.05. Analyses were performed with Python (version 3.11) and statsmodels (version 0.14).
