## mvmr_core.py —— 多变量 IVW（MVMR）、条件 F 与两步中介的统计核心
## 与 Burgess et al. 2015 (MVMR-IVW) 及 Sanderson & Windmeijer 2016 / Sanderson et al. 2019 (conditional F) 对齐；
## 工具变量经距离聚类 + Ensembl 1000G EUR r²<0.001 核验，按独立工具设 LD 协方差为对角。
import numpy as np
from scipy import stats


def mv_ivw(Bx, by, se_y, se_x=None, include_exp_var=False, random_effects=True):
    """多变量 IVW（两样本，独立工具）。Bx: J×K；by, se_y: J。"""
    Bx = np.asarray(Bx, dtype=float)
    by = np.asarray(by, dtype=float)
    se_y = np.asarray(se_y, dtype=float)
    J, K = Bx.shape
    if J <= K:
        return None
    var_y = se_y ** 2
    if include_exp_var and se_x is not None:
        se_x = np.asarray(se_x, dtype=float)
        var_y = var_y + np.sum((Bx * se_x) ** 2, axis=1)
    w = 1.0 / var_y
    XtWX = Bx.T @ (w[:, None] * Bx)
    if np.linalg.cond(XtWX) > 1e12:
        return None
    invXtWX = np.linalg.inv(XtWX)
    beta = invXtWX @ (Bx.T @ (w * by))
    resid = by - Bx @ beta
    df = J - K
    Q = float(np.sum(w * resid ** 2))
    phi = max(1.0, Q / df) if random_effects else 1.0
    cov = invXtWX * phi
    se = np.sqrt(np.diag(cov))
    pval = 2 * stats.norm.sf(np.abs(beta / se))
    ci_low = beta - 1.96 * se
    ci_high = beta + 1.96 * se
    return dict(method="MVMR-IVW", nsnp=J, nexposure=K, beta=beta, se=se,
                pval=pval, ci_low=ci_low, ci_high=ci_high,
                or_=np.exp(beta), or_low=np.exp(ci_low), or_high=np.exp(ci_high),
                Q=Q, Q_df=df, Q_pval=float(stats.chi2.sf(Q, df)),
                overdispersion=phi, cov=cov)


def conditional_f(Bx, se_x):
    """两样本条件 F（Sanderson & Windmeijer 2016, PMID 29129953; Sanderson et al. 2019, PMID 30535378）。

    F_{k|-k} = min_delta (gamma_k - gamma_{-k} delta)'
               [h(delta) Sigma_gamma h(delta)']^{-1}
               (gamma_k - gamma_{-k} delta) / (J - K + 1)
    独立工具与独立暴露 GWAS 下 Sigma_gamma 为对角，迭代 WLS 求 delta，
    权重 w_j = 1 / (se_{j,k}^2 + sum_m delta_m^2 se_{j,m}^2)。
    """
    Bx = np.asarray(Bx, dtype=float)
    se_x = np.asarray(se_x, dtype=float)
    J, K = Bx.shape
    if J <= K:
        return np.full(K, np.nan)
    out = np.full(K, np.nan)
    for k in range(K):
        cols = [c for c in range(K) if c != k]
        Z = Bx[:, cols]
        sz = se_x[:, cols]
        x = Bx[:, k]
        sx = se_x[:, k]
        delta = np.zeros(K - 1)
        for _ in range(20):
            v = sx ** 2 + np.sum((sz * delta) ** 2, axis=1)
            w = 1.0 / v
            ZwZ = Z.T @ (w[:, None] * Z)
            if np.linalg.cond(ZwZ) > 1e12:
                break
            new_delta = np.linalg.solve(ZwZ, Z.T @ (w * x))
            if np.max(np.abs(new_delta - delta)) < 1e-9:
                delta = new_delta
                break
            delta = new_delta
        v = sx ** 2 + np.sum((sz * delta) ** 2, axis=1)
        r = x - Z @ delta
        Q = float(np.sum(r ** 2 / v))
        out[k] = Q / (J - K + 1)
    return out


def mv_egger(Bx, by, se_y):
    """MVMR-Egger（截距评估多效性；J > K+1 时可用）。"""
    Bx = np.asarray(Bx, dtype=float)
    by = np.asarray(by, dtype=float)
    w = 1.0 / np.asarray(se_y, dtype=float) ** 2
    J, K = Bx.shape
    if J <= K + 1:
        return None
    X = np.column_stack([np.ones(J), Bx])
    XtWX = X.T @ (w[:, None] * X)
    if np.linalg.cond(XtWX) > 1e12:
        return None
    inv = np.linalg.inv(XtWX)
    coef = inv @ (X.T @ (w * by))
    r = by - X @ coef
    df = J - K - 1
    phi = max(1.0, float(np.sum(w * r ** 2)) / df)
    se = np.sqrt(np.diag(inv) * phi)
    t = coef / se
    p = 2 * stats.t.sf(np.abs(t), df)
    return dict(intercept=float(coef[0]), intercept_se=float(se[0]),
                intercept_pval=float(p[0]), beta=coef[1:], se=se[1:], pval=p[1:])


def indirect_delta(a, se_a, b, se_b):
    """a×b 的 delta 法标准误与 P 值。"""
    ind = a * b
    se = float(np.sqrt((b * se_a) ** 2 + (a * se_b) ** 2))
    p = float(2 * stats.norm.sf(abs(ind / se))) if se > 0 else np.nan
    return dict(indirect=float(ind), se=se, ci_low=float(ind - 1.96 * se),
                ci_high=float(ind + 1.96 * se), pval=p)


def ensembl_ld_r2(rsids, population="1000GENOMES:phase_3:EUR"):
    """通过 Ensembl REST 查询 1000G EUR 两两 r²（仅用于工具独立性核验）。"""
    import requests, time
    n = len(rsids)
    cache = {}
    for i in range(n):
        for j in range(i + 1, n):
            key = (rsids[i], rsids[j])
            url = f"https://rest.ensembl.org/ld/human/pairwise/{key[0]}/{key[1]}"
            try:
                r = requests.get(url, params={"population_name": population},
                                 headers={"Content-Type": "application/json"}, timeout=20)
                if r.ok and r.json():
                    cache[key] = float(r.json()[0].get("r2", 0.0))
                else:
                    cache[key] = np.nan
            except Exception:
                cache[key] = np.nan
            time.sleep(0.05)
    return cache
