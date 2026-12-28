## make_mr_figures.py —— 生成手稿 B 的 STROBE-MR 推荐图（散点图、留一法、MVMR/中介）
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
FIG = os.path.join("D:/2026.12/衰弱的转变与糖尿病足/手稿B/figures")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 220, "savefig.dpi": 220})

mr = json.load(open(os.path.join(RES, "mr_results.json"), encoding="utf-8"))
mvm = json.load(open(os.path.join(RES, "mvmr_mediation_results.json"), encoding="utf-8"))

# ---------- 图 1：FI→DPAD 散点图 + IVW 拟合线 ----------
d = pd.read_csv(os.path.join(RES, "DPAD_forward_harmonised.tsv"), sep="\t")
x, y = d["beta_exp"].values, d["beta_out"].values
sx, sy = d["se_exp"].values, d["se_out"].values
# 与主分析完全一致：无截距 WLS + 乘性随机效应（mr_core.mr_ivw / TwoSampleMR::mr_ivw）
from mr_core import mr_ivw
ivw_main = mr_ivw(x, y, sx, sy)
slope = float(ivw_main["b"])
se_slope = float(ivw_main["se"])
xs = np.linspace(x.min() - 0.005, x.max() + 0.005, 100)
fit = slope * xs
band = 1.96 * se_slope * np.abs(xs)

fig, ax = plt.subplots(figsize=(6.2, 4.4))
ax.fill_between(xs, fit - band, fit + band, color="#cfe3f2", alpha=0.65, label="IVW 95% CI (band)")
ax.plot(xs, fit, color="#1f6fb2", lw=1.8, label=f"IVW slope={slope:.3f} (SE {se_slope:.3f})")
ax.errorbar(x, y, xerr=1.96 * sx, yerr=1.96 * sy, fmt="o", color="#333333",
            ecolor="#b0b0b0", elinewidth=0.8, capsize=2, markersize=4.5)
for _, r in d.iterrows():
    if r["rsid"] in ("rs9275160", "rs82334", "rs2396766"):
        ax.annotate(r["rsid"], (r["beta_exp"], r["beta_out"]),
                    xytext=(5, 5), textcoords="offset points", fontsize=7.5)
ax.axhline(0, color="#888888", lw=0.7, ls="--")
ax.set_xlabel("FI effect (β per allele, GCST90020053)")
ax.set_ylabel("DPAD effect (log OR per allele, FinnGen R7)")
ax.set_title("FI → DPAD: SNP-level effects and IVW fit (14 instruments)")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig1_scatter_fi_dpad.png"))
plt.close(fig)

# ---------- 图 2：FI→DPAD 留一法 ----------
fwd = next(a for a in mr["analyses"] if a["direction"] == "FI -> DPAD")
rows = [(r["dropped"], r["b"], r["se"]) for r in fwd["leave_one_out"] if r]
ld = pd.DataFrame(rows, columns=["snp", "b", "se"]).sort_values("b", ascending=False).reset_index(drop=True)

fig, ax = plt.subplots(figsize=(6.6, 5.0))
ypos = np.arange(len(ld))
colors = ["#c0392b" if s == "rs9275160" else "#2b6cb0" for s in ld["snp"]]
for i, r in ld.iterrows():
    c = "#c0392b" if r["snp"] == "rs9275160" else "#2b6cb0"
    ax.errorbar(r["b"], ypos[i], xerr=1.96 * r["se"], fmt="o",
                color=c, ecolor=c, elinewidth=1.1, capsize=2.5, markersize=5)
ax.axvline(0, color="#888888", lw=0.8, ls="--")
ax.axvline(slope, color="#1f6fb2", lw=0.9, ls=":", label=f"Full IVW β={slope:.3f}")
ax.set_yticks(ypos)
ax.set_yticklabels(ld["snp"], fontsize=8)
ax.set_xlabel("IVW β (log OR per 1 FI unit) after excluding the indicated SNP")
ax.set_title("Leave-one-out sensitivity: FI → DPAD")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig2_leave_one_out.png"))
plt.close(fig)

# ---------- 图 3：MVMR 与两步中介 ----------
fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0))
mv = mvm["mvmr"]["ivw"]
names = ["FI", "BMI", "T2D", "EDU"]
labels = ["FI", "BMI", "T2D", "Education"]
cf = mvm["mvmr"]["conditional_f"]
y = np.arange(4)[::-1]
axes[0].errorbar(mv["beta"], y, xerr=1.96 * np.array(mv["se"]), fmt="o",
                 color="#2b6cb0", ecolor="#2b6cb0", capsize=3, markersize=6)
axes[0].axvline(0, color="#888888", lw=0.8, ls="--")
axes[0].set_yticks(y)
axes[0].set_yticklabels([f"{lab} (cond F={cf[n]:.1f})" for n, lab in zip(names, labels)], fontsize=8.5)
axes[0].set_xlabel("Direct effect β (95% CI)")
axes[0].set_title("A. MVMR (62 instruments, DPAD)")
axes[0].grid(axis="x", alpha=0.2)

med = mvm["mediation"]
mnames = ["CRP", "Grip strength", "Walking pace"]
iv = [med[k]["indirect_delta"]["indirect"] for k in ["CRP", "GRIP", "WALK"]]
lo = [med[k]["indirect_delta"]["ci_low"] for k in ["CRP", "GRIP", "WALK"]]
hi = [med[k]["indirect_delta"]["ci_high"] for k in ["CRP", "GRIP", "WALK"]]
y2 = np.arange(3)[::-1]
axes[1].errorbar(iv, y2, xerr=[np.array(iv) - np.array(lo), np.array(hi) - np.array(iv)],
                 fmt="o", color="#b7791f", ecolor="#b7791f", capsize=3, markersize=6)
axes[1].axvline(0, color="#888888", lw=0.8, ls="--")
axes[1].set_yticks(y2)
axes[1].set_yticklabels(mnames, fontsize=8.5)
axes[1].set_xlabel("Indirect effect a×b (delta-method 95% CI)")
axes[1].set_title("B. Two-step mediation MR (FI → mediator → DPAD)")
axes[1].grid(axis="x", alpha=0.2)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig3_mvmr_mediation.png"))
plt.close(fig)
print("figures written:", os.listdir(FIG))
