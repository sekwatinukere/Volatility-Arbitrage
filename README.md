# Volatility-Arbitrage

## Delta-Hedged Volatility Arbitrage: Harvesting the VRP

[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A quantitative framework backtesting delta-hedged ATM straddles to harvest the **Variance Risk Premium (VRP)** across 200 simulated Heston stochastic-volatility markets with realistic transaction costs.

---

## 📌 Overview

The **Variance Risk Premium (VRP)** refers to the structural premium where Implied Volatility (IV) systematically exceeds subsequently Realized Volatility (RV). 

This strategy isolates volatility exposure by holding At-The-Money (ATM) straddles and hedging directional spot risk ($\Delta$) daily. We benchmark three approaches across 200 synthetic 8-year market worlds:
1. **Always Short:** Blindly sells ATM straddles every 21 days and hedges daily.
2. **Short-Only (Filtered):** Sells only when market IV exceeds our realized volatility forecast by $> 1.0\%$ vol.
3. **Two-Sided:** Sells when IV is rich ($> 1.0\%$) and buys when IV is cheap ($< -1.0\%$).

---

## 📊 Backtest Performance (200 Monte Carlo Paths)

Each path models 8 years (2,016 trading days). Transactions include a $0.5$ vol-point entry spread and a $2\text{ bps}$ per-share hedge cost.

| Strategy | Mean Sharpe | Median Sharpe | % Paths Sharpe > 0 | Mean Max DD | Mean Ann. Return |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Short-Only (Filtered)** | **1.48** | **1.49** | **100%** | **-4.0%** | **6.6%** |
| Always Short | 1.29 | 1.28 | 100% | -4.7% | 4.9% |
| Two-Sided (Long/Short) | 0.19 | 0.20 | 68% | -11.0% | 0.9% |

![Strategy Results](vol_arb_results.png)

### Key Takeaways
* **Edge comes from the premium, not directional timing:** Always selling volatility works because the market structurally overprices insurance.
* **Filtering trims drag:** Avoiding trades with thin margins ($s_t \le 0.01$) boosts Sharpe from 1.29 to 1.48 and curbs drawdowns.
* **Do not buy "cheap" volatility:** In an asset class with a persistent VRP, a negative signal ($IV < RV_{\text{forecast}}$) is almost always a model forecast error, not an arbitrage opportunity.

---

## 📐 Mechanics & Mathematics

### 1. Underlying Asset Dynamics (Heston)
Under physical measure $\mathbb{P}$:
$$dS_t = \mu S_t\,dt + \sqrt{v_t}\,S_t\,dW^{(1)}_t$$
$$dv_t = \kappa(\theta - v_t)\,dt + \xi\sqrt{v_t}\,dW^{(2)}_t, \quad d\langle W^{(1)}, W^{(2)}\rangle_t = \rho\,dt$$
*Parameters: $\kappa = 3.0$, $\theta = 0.04$ ($20\%$ long-run vol), $\xi = 0.5$, $\rho = -0.7$, $\mu = 0.05$.*

### 2. Market IV & VRP Formulation
Expected average variance over horizon $T$ is scaled by an institutional premium $\pi = 12\%$ with lognormal noise $\varepsilon_t \sim \mathcal{N}(0, 0.04^2)$:
$$\sigma_t^{\text{imp}} = (1 + \pi)\sqrt{\mathbb{E}^\mathbb{P}\left[\frac{1}{T}\int_0^T v_s\,ds\right]} e^{\varepsilon_t}$$

### 3. Forecast & Alpha Signal
Blends an EWMA of squared returns ($\lambda=0.94$) with the long-run expanding mean:
$$\hat{\sigma}_t^2 = 0.5 \cdot \text{EWMA}_t + 0.5 \cdot \bar{r}_{1:t}^2 \implies s_t = \sigma_t^{\text{imp}} - \hat{\sigma}_t$$

### 4. P&L & Delta-Hedging Accounting
Continuous delta-hedging isolates the volatility spread:
$$d\Pi = \frac{1}{2}\Gamma S^2 \left(\sigma_{\text{real}}^2 - \sigma_{\text{imp}}^2\right)dt$$
Discrete P&L with friction:
$$\text{P\&L}_{\text{net}} = \pm \left(|S_T - K| - V_0 - \sum_{t=1}^h \Delta_{t-1}\Delta S_t \right) - \underbrace{c_{\text{vol}}\mathcal{V}_0}_{\text{spread}} - \underbrace{c_h \sum_{t=1}^h |\Delta_t - \Delta_{t-1}|S_t}_{\text{rebalance cost}}$$

---

## ⚠️ Known Limitations
* **Synthetic Bias:** The VRP is hardcoded into the data generator. Real markets feature volatility regime shifts and unpredictable premium compression.
* **Tail Risk / Jump Understatement:** Standard Heston does not incorporate discrete crash jumps (e.g., Bates model), understating the left-tail risk of short-vol strategies.
* **Surface Simplification:** Assumes a flat ATM strike surface and does not account for volatility smiles or skew.

---

## 🚀 Quickstart

### 1. Installation
```bash
git clone https://github.com/<your-username>/volatility-arbitrage.git
cd volatility-arbitrage
pip install numpy scipy matplotlib pandas
