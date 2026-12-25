"""Exploratory screening rules. Overlapping windows are not uncertainty estimates."""

import numpy as np

from . import Issue


def msd_at(x, lag):
    """Average squared displacements over all particles and origins in bounded chunks."""
    count = len(x) - lag
    batch = max(1, 262144 // x.shape[1])
    total = 0.0
    for start in range(0, count, batch):
        end = min(start + batch, count)
        delta = x[start + lag : end + lag] - x[start:end]
        np.square(delta, out=delta)
        total += float(np.sum(delta))
    return total / (count * x.shape[1])


def describe_fit(t, values):
    """OLS line with free intercept and a separate log-log exponent."""
    if len(t) < 3 or np.any(values <= 0):
        return None
    slope, offset = np.polyfit(t, values, 1)
    alpha = np.polyfit(np.log(t), np.log(values), 1)[0]
    predicted = slope * t + offset
    total = np.sum((values - values.mean()) ** 2)
    r2 = float(1 - np.sum((values - predicted) ** 2) / total) if total else None
    line_alpha = None
    if np.all(predicted > 0):
        line_alpha = float(np.polyfit(np.log(t), np.log(predicted), 1)[0])
    if not np.isfinite([alpha, slope, offset]).all():
        raise Issue("NUMERICAL_ERROR")
    return dict(
        window_ps=[float(t[0]), float(t[-1])],
        points=len(t),
        alpha=float(alpha),
        slope_A2_ps=float(slope),
        intercept_A2=float(offset),
        r2=r2,
        alpha_of_line=line_alpha,
    )


def screen(primary, windows):
    """Abstain when proxies disagree. Never search for a more favorable window."""
    if not primary or primary["slope_A2_ps"] <= 0:
        return "rejected", "NO_SUPPORTED_DIFFUSIVE_WINDOW", None
    slopes = [fit["slope_A2_ps"] for fit in [primary, *windows] if fit]
    spread = (max(slopes) - min(slopes)) / primary["slope_A2_ps"]
    alpha = primary["alpha"]
    r2 = primary["r2"] or 0
    if not 0.8 <= alpha <= 1.2:
        if alpha < 0.8 and r2 >= 0.98 and primary["intercept_A2"] > 0:
            return "needs_review", "INTERCEPT_ALPHA_DISAGREEMENT", spread
        return "rejected", "NO_SUPPORTED_DIFFUSIVE_WINDOW", spread
    if r2 < 0.95:
        return "needs_review", "WEAK_LINEAR_FIT", spread
    if len(slopes) < 3 or min(slopes) <= 0 or spread > 0.20:
        return "needs_review", "WINDOW_SENSITIVE", spread
    return "provisional", None, spread


def diagnose(x, dt, result):
    n = len(x)
    cache = {}

    def sample(lags):
        for lag in lags:
            if lag not in cache:
                cache[lag] = msd_at(x, int(lag))
        return np.array([cache[k] for k in lags])

    lags = np.unique(np.geomspace(1, n // 4, 50).astype(int))
    y = sample(lags)
    t = lags * dt
    fit = (lags >= n // 20) & (y > 0)
    primary = describe_fit(t[fit], y[fit])
    windows = []
    for low, high in ((0.1, 0.4), (0.2, 0.5)):
        k = np.unique(np.rint(np.linspace(low * n, high * n, 14)).astype(int))
        windows.append(describe_fit(k * dt, sample(k)))
    status, reason, spread = screen(primary, windows)
    result.update(
        status=status,
        lags_ps=t.tolist(),
        msd_A2=y.tolist(),
        method="3D self MSD; angstrom, ps; unweighted linear fit",
        fit_indices=np.flatnonzero(fit).tolist(),
        diagnostics=dict(primary=primary, sensitivity=windows, relative_slope_range=spread),
    )
    warnings = result["warnings"]
    warnings.append("HEURISTIC_WINDOW")
    if spread is not None and spread > 0.20:
        warnings.append("WINDOW_SENSITIVE")
    if primary:
        result.update(alpha=primary["alpha"], fit_window_ps=primary["window_ps"])
    if reason:
        return dict(result, reason=reason, warning=reason)
    warnings.append("UNCERTAINTY_NOT_ESTIMATED")
    return dict(
        result, D_cm2_s=primary["slope_A2_ps"] / 6 * 1e-4, warning="UNCERTAINTY_NOT_ESTIMATED"
    )
