## patch_steiger.py —— 用修正后的样本量口径重算 mr_results.json 的 Steiger 与 mRnd 功效
## 依据：正向结局二分类 N=ncase+ncontrol，反向结局连续 FI N=175226。
import os, json
import pandas as pd
from mr_core import mr_steiger, mRnd_power

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
P = os.path.join(RES, "mr_results.json")
N_FI = 175226.0
N = {"DPAD": (11197, 225597), "DPN": (1048, 374434)}

d = json.load(open(P, encoding="utf-8"))
for a in d["analyses"]:
    label = a["label"]
    direction = a["direction"]
    is_rev = "-> FI" in direction
    fn = f"{label}_{'reverse' if is_rev else 'forward'}_harmonised.tsv"
    sub = pd.read_csv(os.path.join(RES, fn), sep="\t")
    n_exp = (N[label][0] + N[label][1]) if is_rev else N_FI
    n_out = N_FI if is_rev else (N[label][0] + N[label][1])
    a["steiger"] = mr_steiger(sub["pval_exp"].values, sub["pval_out"].values, n_exp, n_out)
    if not is_rev:
        a["power_or120"] = mRnd_power(n_out, a["steiger"]["r2_exp"], 1.20, 0.05, *N[label])
    print(direction, "steiger_p", a["steiger"]["steiger_pval"],
          "r2_exp", round(a["steiger"]["r2_exp"], 7),
          "r2_out", round(a["steiger"]["r2_out"], 7),
          "power", a.get("power_or120"))
json.dump(d, open(P, "w", encoding="utf-8"), ensure_ascii=False, indent=2, default=str)
print("PATCHED", P)
