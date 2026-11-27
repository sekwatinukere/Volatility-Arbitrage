"""
Volatility Arbitrage: Delta-Hedged Straddle Strategy
====================================================
Idea: trade the gap between implied volatility (IV) and forecast realised
volatility (RV). Sell delta-hedged straddles when IV >> forecast RV,
buy them when IV << forecast RV.

Data: Simulated Heston stochastic-vol paths (P-measure) with option IV
generated as the P-expected variance plus a variance risk premium and noise.
Run:  python vol_arb.py
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import norm

# ----------------------------------------------------------------- config
DAYS = 252
H = 21                      # option tenor / holding period (trading days)
N_YEARS = 8
TC_HEDGE = 0.0002           # 2 bps of notional traded per hedge rebalance
SPREAD_VOL = 0.005          # 0.5 vol point bid/ask cost on entry (paid on vega)
THRESH = 0.01               # 1 vol-point signal threshold
HEAVY = dict(kappa=3.0, theta=0.04, xi=0.5, rho=-0.7, mu=0.05)   # P-measure
VRP_MULT = 0.12             # IV = (1 + VRP_MULT) * sqrt(E^P[avg variance])


# ------------------------------------------------------- 1. data simulation
def simulate_heston(n, seed, S0=100.0, p=HEAVY):
    """Full-truncation Euler scheme for the Heston model:
        dS = mu S dt + sqrt(v) S dW1
        dv = kappa (theta - v) dt + xi sqrt(v) dW2,   corr(dW1,dW2)=rho
    """
    rng = np.random.default_rng(seed)
    dt = 1 / DAYS
    S, v = np.empty(n + 1), np.empty(n + 1)
    S[0], v[0] = S0, p["theta"]
    z1 = rng.standard_normal(n)
    z2 = p["rho"] * z1 + np.sqrt(1 - p["rho"] ** 2) * rng.standard_normal(n)
    for t in range(n):
        vp = max(v[t], 0.0)
        S[t + 1] = S[t] * np.exp((p["mu"] - 0.5 * vp) * dt + np.sqrt(vp * dt) * z1[t])
        v[t + 1] = v[t] + p["kappa"] * (p["theta"] - vp) * dt \
            + p["xi"] * np.sqrt(vp * dt) * z2[t]
    return S, np.maximum(v, 1e-6), rng


def implied_vol(v, rng, T=H / DAYS, p=HEAVY, prem=VRP_MULT, noise=0.04):
    """ATM IV = (1 + prem) * sqrt(E^P[average variance over T]) * lognormal noise, with
        E^P[(1/T) int_0^T v ds] = theta + (v - theta)(1 - e^{-kappa T}) / (kappa T)
    'prem' is the variance risk premium (investors overpay for insurance);
    the noise term is sentiment / microstructure error unrelated to true vol.
    """
    k, th = p["kappa"], p["theta"]
    avg_var = th + (v - th) * (1 - np.exp(-k * T)) / (k * T)
    return (1 + prem) * np.sqrt(avg_var) * np.exp(noise * rng.standard_normal(len(v)))


# ------------------------------------------------------ 2. vol forecasting
def forecast_vol(S, lam=0.94, a=0.5):
    """sigma_hat^2_t = a * EWMA_t + (1-a) * long-run mean (expanding), annualised.
       EWMA_t = lam * EWMA_{t-1} + (1-lam) * r_t^2
    """
    r = np.diff(np.log(S), prepend=np.nan)
    r2 = np.nan_to_num(r ** 2) * DAYS
    ewma = np.empty_like(r2)
    ewma[0] = r2[1] if len(r2) > 1 else 0
    for t in range(1, len(r2)):
        ewma[t] = lam * ewma[t - 1] + (1 - lam) * r2[t]
    lr = np.cumsum(r2) / np.arange(1, len(r2) + 1)
    return np.sqrt(a * ewma + (1 - a) * lr)


# ------------------------------------------------------- 3. Black-Scholes
def straddle(S, K, T, sigma):
    """Return (price, delta, vega) of an ATM straddle, r = q = 0."""
    d1 = (np.log(S / K) + 0.5 * sigma ** 2 * T) / (sigma * np.sqrt(T))
    d2 = d1 - sigma * np.sqrt(T)
    price = S * (2 * norm.cdf(d1) - 1) - K * (2 * norm.cdf(d2) - 1)
    delta = 2 * norm.cdf(d1) - 1
    vega = 2 * S * norm.pdf(d1) * np.sqrt(T)
    return price, delta, vega


# ---------------------------------------------------------- 4. backtester
def backtest(S, iv, sig_hat, mode="signal", thresh=THRESH):
    """Open one 21-day ATM straddle every H days, delta-hedge daily at entry IV.
    Long-straddle P&L = |S_T-K| - V0 - sum_t Delta_{t-1}(S_t - S_{t-1}) - costs
    Return on notional = P&L / S_0.
    """
    rows = []
    for t0 in range(DAYS, len(S) - H, H):
        spread = iv[t0] - sig_hat[t0]
        if mode == "two_sided":         # sell rich vol, buy cheap vol
            if spread > thresh:
                side = -1
            elif spread < -thresh:
                side = +1
            else:
                continue
        elif mode == "short_only":      # only sell when IV is rich vs forecast
            if spread > thresh:
                side = -1
            else:
                continue
        else:                           # "always_short" benchmark
            side = -1
        K, S0, sig = S[t0], S[t0], iv[t0]
        V0, delta, vega0 = straddle(S0, K, H / DAYS, sig)
        hedge_pnl, cost = 0.0, SPREAD_VOL * vega0
        for k in range(1, H + 1):
            hedge_pnl += -delta * (S[t0 + k] - S[t0 + k - 1])
            if k < H:
                _, new_delta, _ = straddle(S[t0 + k], K, (H - k) / DAYS, sig)
                cost += TC_HEDGE * abs(new_delta - delta) * S[t0 + k]
                delta = new_delta
        payoff = abs(S[t0 + H] - K)
        gross = side * (payoff - V0 + hedge_pnl)
        rv = np.sqrt(np.sum(np.diff(np.log(S[t0:t0 + H + 1])) ** 2) * DAYS / H)
        rows.append(dict(t0=t0, side=side, iv=sig, rv_fwd=rv, vrp=sig - rv,
                         ret=(gross - cost) / S0))
    return pd.DataFrame(rows)


def metrics(df):
    r = df["ret"]
    tpy = DAYS / H
    eq = (1 + r).cumprod()
    dd = (eq / eq.cummax() - 1).min()
    return dict(trades=len(r), mean_ret=r.mean(), hit=(r > 0).mean(),
                sharpe=r.mean() / r.std() * np.sqrt(tpy) if r.std() > 0 else np.nan,
                max_dd=dd, total=eq.iloc[-1] - 1)


# --------------------------------------------------------------- 5. main
MODES = ["two_sided", "short_only", "always_short"]


def run(seed):
    n = N_YEARS * DAYS
    S, v, rng = simulate_heston(n, seed)
    iv = implied_vol(v, rng)
    sh = forecast_vol(S)
    return S, iv, sh, {m: backtest(S, iv, sh, m) for m in MODES}


if __name__ == "__main__":
    S, iv, sh, res = run(seed=7)
    print("=== Single path (seed 7) ===")
    for m in MODES:
        print(f"{m:13s}", {k: round(float(v), 4) for k, v in metrics(res[m]).items()})

    # Monte-Carlo robustness across 200 independent worlds
    mc = {m: [] for m in MODES}
    for sd in range(200):
        _, _, _, r = run(sd)
        for m in MODES:
            if len(r[m]) > 5:
                mc[m].append(metrics(r[m]))
    mc = {m: pd.DataFrame(x) for m, x in mc.items()}
    print("\n=== Monte Carlo, 200 paths ===")
    for m in MODES:
        d = mc[m]
        print("%-13s mean Sharpe %5.2f | median %5.2f | paths>0: %3.0f%% | mean MaxDD %5.1f%% | mean ann.ret %5.1f%%"
              % (m, d.sharpe.mean(), d.sharpe.median(), 100 * (d.sharpe > 0).mean(),
                 100 * d.max_dd.mean(), 100 * d.mean_ret.mean() * DAYS / H))
    t = res["always_short"]
    print("Mean VRP (IV - fwd RV), seed 7: %.2f vol pts" % (100 * t.vrp.mean()))

    # ------------------------------------------------------------- plots
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    ax[0, 0].plot(iv, label="Implied vol", lw=.8)
    ax[0, 0].plot(sh, label="Forecast RV", lw=.8)
    ax[0, 0].set_title("IV vs forecast realised vol"); ax[0, 0].legend()
    for m in MODES:
        ax[0, 1].plot((1 + res[m].ret).cumprod().values, label=m)
    ax[0, 1].set_title("Equity curves (per-notional, seed 7)"); ax[0, 1].legend()
    ax[1, 0].hist(res["short_only"].ret, bins=25, color="C2")
    ax[1, 0].set_title("Short-only: trade return distribution")
    for m in MODES:
        ax[1, 1].hist(mc[m].sharpe, bins=25, alpha=.5, label=m)
    ax[1, 1].set_title("Monte Carlo Sharpe (200 paths)"); ax[1, 1].legend()
    plt.tight_layout(); plt.savefig("/mnt/user-data/outputs/vol_arb_results.png", dpi=130)
    print("\nSaved vol_arb_results.png")
