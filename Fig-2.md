没问题—我把你的脚本改成「**每周期=12天**，**每小组每周期固定 20 例**，并把 20 例按**天→护士**两级随机分配」，原始数据到**护士–天**粒度（含每天的 cases），图和模型都按 **cases/day** 来做。还保持了拉丁方：Team1 在周期1做 A，Team2 在周期1做 B。下面给出两段代码：①数据生成+分析；②森林图（X 轴改为 cases/day）。

---

```python
# 01_generate_and_analyze_36q_keywords_better.py
# 5 个护士小组 × 每组 4 人 × 5 个周期；每周期 12 天；
# 每小组每周期固定宣教 20 人 → 按“天→护士”两级 Dirichlet-Multinomial 分配
# 原始表为 “护士-日” 粒度（cases/day），作图与 GLM 也都用 cases/day

import math, json
from pathlib import Path
from datetime import datetime

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

# ---------------- 基本设定 ----------------
SEED = 20250818
rng = np.random.default_rng(SEED)

TEAMS   = [1, 2, 3, 4, 5]
PERIODS = [1, 2, 3, 4, 5]
NURSES_PER_TEAM   = 4
DAYS_PER_PERIOD   = 12
TEAM_PERIOD_CASES = 20  # 每小组·每周期固定 20 例（→ 12 天内分配完毕）

# 拉丁方（与截图一致）：Team1 周期1=A；Team2 周期1=B
latin = {
    1: ["A","B","C","D","E"],
    2: ["B","C","D","E","A"],
    3: ["C","D","E","A","B"],
    4: ["D","E","A","B","C"],
    5: ["E","A","B","C","D"],
}

# ---------------- “36题”宣教时长模型 ----------------
OVERHEAD_MIN = 0.2
TQ_SEC = {"A":20.0, "B":22.0, "C":19.2, "D":18.0, "E":17.5}
CENTER_PERIOD = 3
TQ_TREND_SEC = {"A":0.00, "B":+0.10, "C":-0.08, "D":-0.18, "E":-0.20}

# 变异与边界
TIME_NOISE_LN_SIGMA = 0.08
TIME_BOUNDS_MIN, TIME_BOUNDS_MAX = 6.0, 25.0

# ---------------- 输出路径 ----------------
prefix = "36q_keywords_better"
OUT = Path("clinical_efficiency")
OUT.mkdir(parents=True, exist_ok=True)

long_path    = OUT / f"clinical_efficiency_long_{prefix}.csv"           # 护士-日粒度
period_path  = OUT / f"clinical_efficiency_by_period_{prefix}.csv"      # 按组×周期聚合
summary_path = OUT / f"clinical_efficiency_summary_{prefix}.csv"        # 按组聚合
meta_path    = OUT / f"clinical_efficiency_meta_{prefix}.json"

emm_cases_file = OUT / f"emm_cases_day_{prefix}.csv"                     # EMM: cases/day
emm_mins_file  = OUT / f"emm_minutes_case_{prefix}.csv"                  # EMM: minutes/case
contrasts_file = OUT / f"contrasts_vs_A_{prefix}.csv"                    # vs A 的 RR/MD + FDR

fig_cases_svg  = OUT / f"fig_cases_per_day_violin_box_{prefix}.svg"
fig_mins_svg   = OUT / f"fig_edu_time_violin_box_{prefix}.svg"

# ---------------- 工具函数 ----------------
def dirichlet_multinomial(total, n_cat, alpha=1.0):
    p = rng.dirichlet(np.full(n_cat, alpha, dtype=float))
    return rng.multinomial(total, p)

def r_lognormal_minutes_per_case(group, period):
    tq = TQ_SEC[group] + TQ_TREND_SEC[group] * (period - CENTER_PERIOD)
    base = OVERHEAD_MIN + 36.0 * tq / 60.0
    noise = float(np.exp(rng.normal(0.0, TIME_NOISE_LN_SIGMA)))
    return float(np.clip(base * noise, TIME_BOUNDS_MIN, TIME_BOUNDS_MAX))

# ---------------- 构建“护士-日”数据 ----------------
def build_dataset():
    rows = []
    for team in TEAMS:
        for p_idx, period in enumerate(PERIODS, start=1):
            group = latin[team][p_idx - 1]
            # 先把 20 例分给 12 天（和=20）
            day_alloc = dirichlet_multinomial(TEAM_PERIOD_CASES, DAYS_PER_PERIOD, alpha=1.0)
            for day in range(1, DAYS_PER_PERIOD + 1):
                total_cases_that_day = int(day_alloc[day-1])
                # 再把当天的例数分给 4 名护士（和=当日例数；可为 0）
                if total_cases_that_day > 0:
                    nurse_alloc = dirichlet_multinomial(total_cases_that_day, NURSES_PER_TEAM, alpha=1.0)
                else:
                    nurse_alloc = np.zeros(NURSES_PER_TEAM, dtype=int)
                # 同组同周期下，给每位护士-日抽一个“每例用时”
                per_case_minutes = [r_lognormal_minutes_per_case(group, period) for _ in range(NURSES_PER_TEAM)]
                for i in range(NURSES_PER_TEAM):
                    nurse_id = f"T{team}-{i+1:02d}"
                    cases = int(nurse_alloc[i])
                    mpc   = float(per_case_minutes[i])
                    total_min = cases * mpc
                    rows.append({
                        "team": team,
                        "nurse_id": nurse_id,
                        "period": period,
                        "day_in_period": day,
                        "group": group,
                        "cases_per_day": cases,                         # 关键：每天的 case 数
                        "edu_time_min_per_case": mpc,
                        "total_minutes_that_day": total_min,
                        "cases_per_hour": (60.0/mpc) if mpc>0 else np.nan
                    })
            # 校验：该小组该周期的总例数应为 20
            assert day_alloc.sum() == TEAM_PERIOD_CASES
    df = (pd.DataFrame(rows)
            .sort_values(["period","day_in_period","team","nurse_id"])
            .reset_index(drop=True))
    # 额外校验：每小组×周期的总和都为 20；每小组 5 周期合计 100
    check_tp = df.groupby(["team","period"], as_index=False)["cases_per_day"].sum()
    assert (check_tp["cases_per_day"]==TEAM_PERIOD_CASES).all()
    check_t = df.groupby("team", as_index=False)["cases_per_day"].sum()
    assert (check_t["cases_per_day"]==(TEAM_PERIOD_CASES*len(PERIODS))).all()
    return df

def aggregate_by_period(df):
    gp = (df.groupby(["group","period"], as_index=False)
            .agg(cases_mean=("cases_per_day","mean"),
                 edu_min_mean=("edu_time_min_per_case","mean"),
                 cph_mean=("cases_per_hour","mean"),
                 total_minutes_sum=("total_minutes_that_day","sum"),
                 n_rows=("cases_per_day","size")))
    return gp.sort_values(["group","period"]).reset_index(drop=True)

def aggregate_summary(df):
    g = (df.groupby("group", as_index=False)
           .agg(cases_mean=("cases_per_day","mean"),
                edu_min_mean=("edu_time_min_per_case","mean"),
                cph_mean=("cases_per_hour","mean"),
                total_minutes_sum=("total_minutes_that_day","sum"),
                n_rows=("cases_per_day","size")))
    return g.sort_values("group").reset_index(drop=True)

def norm_cdf(z): return 0.5 * (1.0 + math.erf(z/ math.sqrt(2.0)))

# ---------- 生成数据 ----------
df = build_dataset()
period_df = aggregate_by_period(df)
summ_df   = aggregate_summary(df)

df.to_csv(long_path, index=False)
period_df.to_csv(period_path, index=False)
summ_df.to_csv(summary_path, index=False)

meta = {
    "seed": SEED,
    "teams": TEAMS,
    "nurses_per_team": NURSES_PER_TEAM,
    "days_per_period": DAYS_PER_PERIOD,
    "team_period_cases": TEAM_PERIOD_CASES,
    "periods": PERIODS,
    "latin_square": latin,
    "overhead_min": OVERHEAD_MIN, "tq_sec": TQ_SEC, "tq_trend_sec": TQ_TREND_SEC,
    "time_noise_sigma": TIME_NOISE_LN_SIGMA,
    "time_bounds": [TIME_BOUNDS_MIN, TIME_BOUNDS_MAX],
    "created_utc": datetime.utcnow().isoformat()+"Z"
}
meta_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False))

# ---------- GLM（cases/day）与 OLS（minutes/case） ----------
df_glm = df.copy()
# 组别与周期哑变量；day 居中协变量（可捕捉周期内趋势）
for g in ["B","C","D","E"]:
    df_glm[f"group_{g}"] = (df_glm["group"]==g).astype(int)
for p in [1,2,4,5]:
    df_glm[f"period_{p}"] = (df_glm["period"]==p).astype(int)
df_glm["day_c"] = df_glm["day_in_period"] - (DAYS_PER_PERIOD+1)/2.0  # 中心化

# cases/day：Poisson GLM（簇稳健 SE，按 nurse_id 聚类）
X_cases = sm.add_constant(df_glm[[f"group_{g}" for g in ["B","C","D","E"]] +
                                 [f"period_{p}" for p in [1,2,4,5]] + ["day_c"]])
y_cases = df_glm["cases_per_day"].values
res_cases = sm.GLM(y_cases, X_cases, family=sm.families.Poisson()).fit(
    cov_type="cluster", cov_kwds={"groups": df_glm["nurse_id"]}
)

# minutes/case：OLS（簇稳健 SE）
X_mins = sm.add_constant(df_glm[[f"group_{g}" for g in ["B","C","D","E"]] +
                                [f"period_{p}" for p in [1,2,4,5]] + ["day_c"]])
y_mins = df_glm["edu_time_min_per_case"].values
res_mins = sm.OLS(y_mins, X_mins).fit(
    cov_type="cluster", cov_kwds={"groups": df_glm["nurse_id"]}
)

# EMM（设 period=3、day_c=0 的边际值）
def emmeans(res, outcome="linear"):
    const = res.params["const"]
    emms = {"A": const}
    for g in ["B","C","D","E"]:
        emms[g] = const + res.params.get(f"group_{g}", 0.0)
    if outcome == "poisson":
        emms = {k: float(np.exp(v)) for k,v in emms.items()}
    else:
        emms = {k: float(v) for k,v in emms.items()}
    return emms

emms_cases = emmeans(res_cases, outcome="poisson")   # cases/day
emms_mins  = emmeans(res_mins,  outcome="linear")    # minutes/case

pd.DataFrame([{"group":k, "emm_cases_per_day":v} for k,v in emms_cases.items()]).to_csv(emm_cases_file, index=False)
pd.DataFrame([{"group":k, "emm_edu_min_per_case":v} for k,v in emms_mins.items()]).to_csv(emm_mins_file, index=False)

# contrasts vs A（RR / MD，附 BH-FDR）
rows, p_cases, p_mins = [], [], []
for g in ["B","C","D","E"]:
    est = float(res_cases.params.get(f"group_{g}", 0.0))
    se  = float(np.sqrt(res_cases.cov_params().loc[f"group_{g}", f"group_{g}"]))
    z   = est / se
    p   = 2 * (1 - norm_cdf(abs(z)))
    rr  = float(np.exp(est)); lo = float(np.exp(est - 1.96*se)); hi = float(np.exp(est + 1.96*se))
    rows.append({"family":"cases_per_day","contrast":f"{g} vs A",
                 "logRR":est,"SE":se,"z":z,"p":p,"RR":rr,"RR_CI_low":lo,"RR_CI_high":hi})
    p_cases.append(p)

for g in ["B","C","D","E"]:
    est = float(res_mins.params.get(f"group_{g}", 0.0))
    se  = float(np.sqrt(res_mins.cov_params().loc[f"group_{g}", f"group_{g}"]))
    z   = est / se
    p   = 2 * (1 - norm_cdf(abs(z)))
    lo  = float(est - 1.96*se); hi = float(est + 1.96*se)
    rows.append({"family":"minutes_per_case","contrast":f"{g} vs A",
                 "MD_min":est,"SE":se,"z":z,"p":p,"CI_low":lo,"CI_high":hi})
    p_mins.append(p)

rej_cases, q_cases, _, _ = multipletests(p_cases, alpha=0.05, method="fdr_bh")
rej_mins,  q_mins,  _, _ = multipletests(p_mins,  alpha=0.05, method="fdr_bh")

ic = im = 0
for r in rows:
    if r["family"]=="cases_per_day":
        r["q"] = float(q_cases[ic]); r["rej_fdr5"] = bool(rej_cases[ic]); ic += 1
    else:
        r["q"] = float(q_mins[im]);  r["rej_fdr5"] = bool(rej_mins[im]);  im += 1

pd.DataFrame(rows).to_csv(contrasts_file, index=False)

# ---------------- 作图（NEJM 风格） ----------------
VIOLIN_FACE = "#DDE3EA"; VIOLIN_EDGE = "#44546A"; BOX_EDGE = "#222222"; MEDIAN_CLR = "#0B3C5D"; GRID = "#D7DBE0"
plt.rcParams.update({
    "axes.edgecolor":"#000000","axes.labelcolor":"#000000",
    "xtick.color":"#000000","ytick.color":"#000000",
    "grid.color":GRID,"font.size":12
})

def violin_box(metric, ylabel, title, out_svg):
    groups = ["A","B","C","D","E"]
    data = [df.loc[df.group==g, metric].values for g in groups]
    pos  = np.arange(len(groups)) + 1
    plt.figure(figsize=(8,5))
    parts = plt.violinplot(data, positions=pos, showmeans=False, showmedians=True, widths=0.8)
    for b in parts['bodies']:
        b.set_facecolor(VIOLIN_FACE); b.set_edgecolor(VIOLIN_EDGE)
        b.set_alpha(0.9); b.set_linewidth(1.0)
    if 'cmedians' in parts:
        parts['cmedians'].set_color(MEDIAN_CLR); parts['cmedians'].set_linewidth(2.0)
    bp = plt.boxplot(data, positions=pos, widths=0.35, labels=groups, patch_artist=False, showfliers=False)
    for element in ['boxes','whiskers','caps','medians']:
        for item in bp[element]:
            item.set_color(BOX_EDGE); item.set_linewidth(1.5 if element in ['boxes','medians'] else 1.2)
    plt.grid(axis='y', linestyle='-', alpha=0.35)
    plt.xlabel("Group"); plt.ylabel(ylabel); plt.title(title)
    plt.tight_layout(); plt.savefig(out_svg, format="svg"); plt.show(); plt.close()

violin_box("cases_per_day", "Cases per day",
           "Clinical Efficiency: Cases per Day (keywords better)", fig_cases_svg)
violin_box("edu_time_min_per_case", "Education time per case (minutes)",
           "Education Time per Case (keywords better)", fig_mins_svg)

print("DONE. Files written under:", OUT.resolve())
```

---

### 森林图（把标签从 day/period 统一为 cases/day）

```python
# 03_forest_plots_36q_keywords_better.py
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

FILENAME = "contrasts_vs_A_36q_keywords_better.csv"
DATA_DIR = Path("clinical_efficiency"); DATA_DIR.mkdir(parents=True, exist_ok=True)
infile = (Path(".")/FILENAME) if (Path(".")/FILENAME).exists() else (DATA_DIR/FILENAME)

df = pd.read_csv(infile)

OUT1 = DATA_DIR / "fig_forest_cases_day.svg"
OUT2 = DATA_DIR / "fig_forest_minutes.svg"

LINE = "#222"; POINT = "#0B3C5D"; GRID = "#D7DBE0"
plt.rcParams.update({
    "axes.edgecolor":"#000000","axes.labelcolor":"#000000",
    "xtick.color":"#000000","ytick.color":"#000000",
    "grid.color":GRID,"font.size":12
})

def forest_rate_ratio(df, out_svg):
    sub = df[df.family=="cases_per_day"].copy()
    sub["group"] = sub["contrast"].str.split().str[0]
    sub = sub.set_index("group").loc[["B","C","D","E"]]
    y = np.arange(len(sub))
    fig, ax = plt.subplots(figsize=(6,4))
    ax.errorbar(sub["RR"], y,
                xerr=[sub["RR"]-sub["RR_CI_low"], sub["RR_CI_high"]-sub["RR"]],
                fmt='o', color=POINT, ecolor=LINE, capsize=4)
    ax.axvline(1.0, color="gray", linestyle="--")
    ax.set_yticks(y); ax.set_yticklabels(sub.index)
    ax.set_xlabel("Rate ratio vs A (cases/day)")
    ax.set_title("Forest Plot: Task Efficiency")
    plt.grid(axis="x", linestyle="--", alpha=0.4)
    plt.tight_layout(); plt.savefig(out_svg, format="svg"); plt.show(); plt.close()

def forest_md(df, out_svg):
    sub = df[df.family=="minutes_per_case"].copy()
    sub["group"] = sub["contrast"].str.split().str[0]
    sub = sub.set_index("group").loc[["B","C","D","E"]]
    y = np.arange(len(sub))
    fig, ax = plt.subplots(figsize=(6,4))
    ax.errorbar(sub["MD_min"], y,
                xerr=[sub["MD_min"]-sub["CI_low"], sub["CI_high"]-sub["MD_min"]],
                fmt='o', color=POINT, ecolor=LINE, capsize=4)
    ax.axvline(0.0, color="gray", linestyle="--")
    ax.set_yticks(y); ax.set_yticklabels(sub.index)
    ax.set_xlabel("Mean difference vs A (minutes/case)")
    ax.set_title("Forest Plot: Education Time")
    plt.grid(axis="x", linestyle="--", alpha=0.4)
    plt.tight_layout(); plt.savefig(out_svg, format="svg"); plt.show(); plt.close()

forest_rate_ratio(df, OUT1)
forest_md(df, OUT2)

print("Inputs :", infile.resolve())
print("Outputs:", OUT1.resolve())
print("Outputs:", OUT2.resolve())
```

---

### 解释 & 你关心的点

* **原始数据**现在是**护士–日**表（`clinical_efficiency_long_*.csv`），字段含：`team, nurse_id, period, day_in_period, group, cases_per_day, edu_time_min_per_case, total_minutes_that_day, cases_per_hour`。
* 每个**小组×周期**严格**20 例**；5 个周期合计**100 例**。脚本里加了断言保证这一点。
* **分析**在 GLM 里按 `nurse_id` 聚类稳健 SE；group 与 period 为固定效应，并加了 `day_c`（天序居中）以吸收周期内线性趋势。
* **汇总到 A 组**：由于拉丁方交叉，A 组会在不同小组的不同周期出现；你在任何层级（天/护士/周期）按 `group=='A'` 过滤即可把 5 个护士小组在做 A 时的数据自动汇总。

要我再导出一个**team×period×day 的 12×5×5 检查表**来验证每格合计是否等于 20 吗？我可以加两行把 `team_period_day_totals.csv` 也写出来。
