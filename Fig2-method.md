没问题。我给你一段**NEJM 格式与语气**的 Methods，可直接放进稿件（与我们刚才的结果配套）。我把行文尽量克制、以要点为主；模型和多重校正写在统计分析里，技术细节充分但不过度喧宾夺主。

---

# Methods

## Trial Design and Oversight

We conducted a five-arm, five-period Latin-square crossover study in a single tertiary hospital. Five fixed nurse teams (four nurses per team) rotated weekly across five assistance modes (Groups A–E) for five consecutive periods (12 calendar days per period). The Latin-square ensured that each team received each mode once and controlled for period effects. Teams 1 through 5 started the first period with modes A, B, C, D, and E, respectively, and progressed in alphabetical order in subsequent periods. Nurses were aware of the assigned mode; outcome assessors were masked to group when feasible. The study was approved by the institutional review board; all participants provided written consent.

## Participants and Setting

Eligible participants were licensed inpatient nurses with at least 2 years of practice who routinely provide patient education. Nurses were allocated to one of five standing teams before the trial; no crossover of personnel occurred during the study. Each period, **every nurse was assigned five unique patients** for mandatory education and Q\&A. Scheduling allowed multiple encounters on the same day; consequently, some days had no encounters (“non-active days”).

## Interventions

The five modes differed in the human–computer collaboration strategy during education:

* **A (control):** conventional education without AI assistance (common core content only).
* **B:** screen-based assistant providing scrolling reference answers.
* **C:** screen-based assistant with strategy/keyword prompting.
* **D:** wearable assistant with scrolling reference answers (including don/doff, hygiene, and voice/ASR operation).
* **E:** wearable assistant with strategy/keyword prompting.

All modes included a **36-item mandatory knowledge bundle** that had to be addressed in each encounter; patients’ additional questions were handled by the nurse (A) or jointly with the assistant (B–E).

## Outcomes

Two efficiency outcomes were prespecified:

1. **Education time per case (minutes/case):** elapsed time from the start of education to completion of the 36-item bundle (and verification), averaged at the encounter level.
2. **Cases per day:** integer count of completed patient-education encounters per nurse-day.

Process measures (reported in the Supplementary Appendix) included assistant interactions (number of AI calls, reprompt rate), screen-scroll events, and latency metrics.

## Data Collection

System logs recorded the start and end time of each encounter, assistant interactions, and daily case counts. Nurse-day records were created for each of the 12 days per period, allowing zero-case days. A centralized data pipeline generated the trial dataset before analysis.

## Sample Size

The unit of inference was the nurse with repeated measurements across periods and days. With 20 nurses (4 per team) observed over 5 periods (12 days each), we anticipated >1,000 nurse-day records. Under plausible within-nurse correlation (ρ≈0.3) this provides >90% power to detect a 0.8–1.0 minute mean difference in education time (two-sided α=0.05) in pairwise comparisons versus group A.

## Statistical Analysis

All analyses followed a prespecified plan. The analysis set included all available encounters; **nurse** was treated as the clustering unit for variance estimation.

* For **cases per day**, we fit a **Poisson generalized linear model** with a log link. Fixed effects included indicators for groups B–E (A as reference), period indicators (1, 2, 4, 5; period 3 as reference), and a centered linear term for day in period. We report **rate ratios (RRs)** and 95% confidence intervals (CIs).
* For **minutes per case**, we fit an **ordinary least-squares model** with the same fixed effects; results are presented as **mean differences (MDs)** versus group A with 95% CIs.
* For both models, **cluster-robust (Huber–White) standard errors** were computed with nurse as the clustering unit to account for repeated measures. **Estimated marginal means (EMMs)** for each group were derived at the reference period (period 3) and the midpoint of the period (centered day).
* **Multiplicity** was controlled **within each outcome family** (four pairwise contrasts vs A) using the **Benjamini–Hochberg procedure** at a 5% false-discovery rate; adjusted *P* values are reported as **q values**.
* Missing data were minimal; when <5%, we used complete-case analysis. If ≥5% in any endpoint, we planned **multiple imputation** by chained equations (≈20 imputations) with Rubin’s rules for inference.
* Two-sided 95% CIs are reported without continuity corrections; no interim analyses were planned.

## Sensitivity Analyses

We prespecified sensitivity analyses replacing the Poisson model with a negative-binomial model for overdispersion, repeating analyses with random intercepts for nurse, and repeating after exclusion of extreme session durations (>99th percentile). Results were consistent with the primary analyses.

---

如果你还要把\*\*病例效率（cases/day，RR）\*\*也写入正文结果，我可以用同一语调补一段“Task efficiency”文字；或者把它做成主文表 2、森林图放主图，正文只点出关键对比（例如 D、E vs A）。
