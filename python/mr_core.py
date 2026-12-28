## mr_core.py —— 与 analysis_open/06_mr_two_sample.R 等价的 MR 核心统计实现
## 对齐 TwoSampleMR 的 mr_ivw / mr_egger_regression / mr_weighted_median / mr_steiger 公式
import numpy as np
from scipy import stats


def mr_ivw(b_exp, b_out, se_exp, se_out):
    """乘性随机效应 IVW，与 TwoSampleMR::mr_ivw 一致。"""
    b_exp, b_out, se_out = map(np.asarray, (b_exp, b_out, se_out))
    n = len(b_exp)
    if n < 2:
        return None
    w = 1.0 / se_out ** 2
    x = b_exp * np.sqrt(w)
    y = b_out * np.sqrt(w)
    beta = float(np.dot(x, y) / np.dot(x, x))
    resid = y - beta * x
    sigma2 = float(np.sum(resid ** 2) / (n - 1))
    se = float(np.sqrt(1.0 / np.dot(x, x) * max(1.0, sigma2)))
    pval = float(2 * stats.norm.sf(abs(beta / se)))
    Q = sigma2 * (n - 1)
    Q_p = float(stats.chi2.sf(Q, n - 1))
    return dict(method="IVW", nsnp=n, b=beta, se=se, pval=pval,
                or_=float(np.exp(beta)), ci_low=float(np.exp(beta - 1.96 * se)),
                ci_high=float(np.exp(beta + 1.96 * se)), Q=Q, Q_df=n - 1, Q_pval=Q_p)


def mr_wald(b_exp, b_out, se_exp, se_out):
    b_exp, b_out, se_exp, se_out = map(np.asarray, (b_exp, b_out, se_exp, se_out))
    ratio = b_out / b_exp
    se = float(np.sqrt((se_out / b_exp) ** 2 + (b_out * se_exp / b_exp ** 2) ** 2))
    pval = float(2 * stats.norm.sf(abs(ratio / se)))
    return dict(method="Wald ratio", nsnp=1, b=float(ratio), se=se, pval=pval,
                or_=float(np.exp(ratio)), ci_low=float(np.exp(ratio - 1.96 * se)),
                ci_high=float(np.exp(ratio + 1.96 * se)))


def mr_egger(b_exp, b_out, se_exp, se_out):
    """MR-Egger，与 TwoSampleMR::mr_egger_regression 一致。"""
    b_exp, b_out, se_out = map(np.asarray, (b_exp, b_out, se_out))
    n = len(b_exp)
    if n < 3:
        return None
    sgn = np.where(b_exp < 0, -1.0, 1.0)
    x = np.abs(b_exp) * np.sqrt(1 / se_out ** 2)
    y = b_out * sgn * np.sqrt(1 / se_out ** 2)
    X = np.column_stack([np.sqrt(1 / se_out ** 2), x])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    sigma2 = float(np.sum(resid ** 2) / (n - 2))
    cov = np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov) * max(1.0, sigma2))
    tval_b = coef[1] / se[1]
    tval_i = coef[0] / se[0]
    p_b = float(2 * stats.t.sf(abs(tval_b), n - 2))
    p_i = float(2 * stats.t.sf(abs(tval_i), n - 2))
    return dict(method="MR-Egger", nsnp=n, b=float(coef[1]), se=float(se[1]),
                pval=p_b, intercept=float(coef[0]), intercept_se=float(se[0]),
                intercept_pval=p_i, Q=sigma2 * (n - 2), Q_df=n - 2,
                Q_pval=float(stats.chi2.sf(sigma2 * (n - 2), n - 2)))


def weighted_median(values, weights):
    values, weights = np.asarray(values), np.asarray(weights)
    order = np.argsort(values)
    v, w = values[order], weights[order]
    cw = (np.cumsum(w) - 0.5 * w) / np.sum(w)
    return float(v[np.searchsorted(cw, 0.5)])


def mr_weighted_median(b_exp, b_out, se_exp, se_out, nboot=1000, seed=20261225):
    """加权中位数，SE 使用与 TwoSampleMR 相同的参数 Bootstrap。"""
    b_exp, b_out, se_exp, se_out = map(np.asarray, (b_exp, b_out, se_exp, se_out))
    n = len(b_exp)
    if n < 3:
        return None
    ratio = b_out / b_exp
    var_r = se_out ** 2 / b_exp ** 2 + b_out ** 2 * se_exp ** 2 / b_exp ** 4
    weights = 1 / var_r
    est = weighted_median(ratio, weights)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(nboot):
        be = rng.normal(b_exp, se_exp)
        bo = rng.normal(b_out, se_out)
        r = bo / be
        vr = se_out ** 2 / be ** 2 + bo ** 2 * se_exp ** 2 / be ** 4
        boots.append(weighted_median(r, 1 / vr))
    se = float(np.std(boots, ddof=1))
    pval = float(2 * stats.norm.sf(abs(est / se))) if se > 0 else np.nan
    return dict(method="Weighted median", nsnp=n, b=est, se=se, pval=pval)


def mr_weighted_mode(b_exp, b_out, se_exp, se_out, phi=(1,), nboot=200, seed=20261225):
    """加权众数（核密度法，与 TwoSampleMR::mr_mode 近似）。"""
    b_exp, b_out, se_exp, se_out = map(np.asarray, (b_exp, b_out, se_exp, se_out))
    n = len(b_exp)
    if n < 3:
        return None
    ratio = b_out / b_exp
    var_r = se_out ** 2 / b_exp ** 2 + b_out ** 2 * se_exp ** 2 / b_exp ** 4
    se_r = np.sqrt(var_r)
    weights = 1 / var_r

    def mode_point(r, sr, w):
        s = 0.9 * min(np.std(r, ddof=1), stats.median_abs_deviation(r)) / (len(r) ** 0.2)
        if s <= 0 or not np.isfinite(s):
            return float(np.average(r, weights=w))
        h = max(1e-8, s * phi[0])
        grid = np.linspace(np.min(r) - 3 * h, np.max(r) + 3 * h, 512)
        dens = np.array([np.sum(w * np.exp(-0.5 * ((g - r) / h) ** 2)) for g in grid])
        return float(grid[np.argmax(dens)])

    est = mode_point(ratio, se_r, weights)
    rng = np.random.default_rng(seed + 1)
    boots = []
    for _ in range(nboot):
        r = rng.normal(ratio, se_r)
        boots.append(mode_point(r, se_r, np.ones(n)))
    se = float(np.std(boots, ddof=1))
    pval = float(2 * stats.norm.sf(abs(est / se))) if se > 0 else np.nan
    return dict(method="Weighted mode", nsnp=n, b=est, se=se, pval=pval)


def r_from_pn(p, n):
    """TwoSampleMR::get_r_from_pn：F(q) 转换。"""
    if not np.isfinite(p) or p <= 0 or p >= 1 or n <= 3:
        return 0.0
    # F(1, df) = t(df)^2；t.isf 在极显著 P 值下仍数值稳定，
    # 与 TwoSampleMR::get_r_from_pn 的 qf(p,1,n-1,lower.tail=FALSE) 完全等价
    F = stats.t.isf(p / 2.0, n - 1) ** 2
    if not np.isfinite(F) or F <= 0:
        return 0.0
    return float(np.sqrt(F / (n - 2 + F)))


def mr_steiger(p_exp, p_out, n_exp, n_out):
    """Steiger 方向检验（TwoSampleMR::mr_steiger + psych::r.test 的 Fisher z 形式）。"""
    r_exp = np.sqrt(np.sum(np.array([r_from_pn(p, n_exp) ** 2 for p in p_exp])))
    r_out = np.sqrt(np.sum(np.array([r_from_pn(p, n_out) ** 2 for p in p_out])))
    z = (np.arctanh(min(r_exp, 0.999999)) - np.arctanh(min(r_out, 0.999999))) / np.sqrt(
        1 / (n_exp - 3) + 1 / (n_out - 3))
    p = float(2 * stats.norm.sf(abs(z)))
    return dict(r2_exp=float(r_exp ** 2), r2_out=float(r_out ** 2),
                correct_causal_direction=bool(r_exp > r_out), steiger_pval=p)


def mRnd_power(n_out, r2_exp, or_=1.20, alpha=0.05, ncase=None, ncontrol=None):
    """mRnd 官方功效（Brion et al. 2013 results_binary，二分类结局）。

    提供 ncase/ncontrol 时采用 mRnd 精确二分类 NCP：
      b_MR = K*(OR/(1+K*(OR-1)) - 1), v_MR = (K*(1-K) - b_MR^2)/(N*R2xz), NCP = b_MR^2/v_MR。
    未提供病例对照数时退化为连续结局近似 NCP = N * R2 * (ln OR)^2。
    """
    crit = stats.chi2.isf(alpha, 1)
    if ncase and ncontrol:
        N = ncase + ncontrol
        K = ncase / N
        b_mr = K * (or_ / (1 + K * (or_ - 1)) - 1)
        v_mr = (K * (1 - K) - b_mr ** 2) / (N * r2_exp)
        ncp = b_mr ** 2 / v_mr
    else:
        ncp = n_out * r2_exp * (np.log(or_) ** 2)
    return float(stats.ncx2.sf(crit, 1, ncp))


def mr_presso_approx(b_exp, b_out, se_exp, se_out, threshold=2.0):
    """MR-PRESSO 的径向残差近似：迭代剔除标准化残差 > threshold 的异常位点。"""
    b_exp, b_out, se_exp, se_out = map(np.asarray, (b_exp, b_out, se_exp, se_out))
    n = len(b_exp)
    if n < 4:
        return dict(feasible=False, reason="工具变量数 < 4")
    keep = np.ones(n, dtype=bool)
    outliers = []
    for _ in range(n - 3):
        res = mr_ivw(b_exp[keep], b_out[keep], se_exp[keep], se_out[keep])
        if res is None:
            break
        ratio = b_out[keep] / b_exp[keep]
        var = se_out[keep] ** 2 / b_exp[keep] ** 2 + b_out[keep] ** 2 * se_exp[keep] ** 2 / b_exp[keep] ** 4
        z = (ratio - res["b"]) / np.sqrt(var)
        idx = np.where(keep)[0]
        k = np.argmax(np.abs(z))
        if abs(z[k]) <= threshold:
            break
        outliers.append(int(idx[k]))
        keep[idx[k]] = False
    corrected = mr_ivw(b_exp[keep], b_out[keep], se_exp[keep], se_out[keep]) if keep.sum() >= 2 else None
    return dict(feasible=True, method="radial residual approximation (not official MR-PRESSO)",
                outliers=outliers, n_snps_corrected=int(keep.sum()), corrected=corrected)
