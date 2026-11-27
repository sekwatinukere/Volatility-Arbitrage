# Volatility Arbitrage: Harvesting the Variance Risk Premium with Delta-Hedged Straddles

**Research report. Code: `vol_arb.py`. Figure: `vol_arb_results.png`**

## 1. Abstract
Implied volatility (IV) tends to exceed subsequently realised volatility (RV). This gap is the **variance risk premium (VRP)**. We build a delta-hedged ATM straddle strategy that sells volatility when IV is rich relative to a forecast of RV and (in one variant) buys it when IV is cheap. On 200 simulated Heston-model worlds (8 years each, with transaction costs), the **short-only filtered strategy has a mean Sharpe ratio of 1.48**, versus 1.29 for always selling volatility and 0.19 for the two-sided strategy. Because the premium is built into the simulation, these results show how the strategy behaves given a premium. They do not show that a premium exists in any market.

## 2. Theory

**2.1 Underlying dynamics (Heston, physical measure P)**

$$dS_t=\mu S_t\,dt+\sqrt{v_t}\,S_t\,dW^{(1)}_t,\qquad dv_t=\kappa(\theta-v_t)\,dt+\xi\sqrt{v_t}\,dW^{(2)}_t,\qquad d\langle W^{(1)},W^{(2)}\rangle_t=\rho\,dt$$

Parameters: $\kappa=3,\ \theta=0.04\ (20\%\text{ vol}),\ \xi=0.5,\ \rho=-0.7,\ \mu=5\%$.

**2.2 Implied volatility and the VRP.** The expected average variance over horizon $T$ is

$$\mathbb{E}^{P}\!\left[\frac1T\int_0^T v_s\,ds\right]=\theta+(v_t-\theta)\,\frac{1-e^{-\kappa T}}{\kappa T}$$

Market IV is modelled as this expectation scaled by a premium $\pi=12\%$, with lognormal noise $\varepsilon_t\sim N(0,0.04^2)$:

$$\sigma^{imp}_t=(1+\pi)\sqrt{\mathbb{E}^{P}\!\left[\tfrac1T\!\int_0^T v_s\,ds\right]}\;e^{\varepsilon_t}$$

**2.3 Realised variance forecast.** An EWMA of squared returns is blended with the expanding long-run mean:

$$\text{EWMA}_t=\lambda\,\text{EWMA}_{t-1}+(1-\lambda)\,r_t^2\cdot 252,\quad \lambda=0.94,\qquad \hat\sigma_t^2=a\,\text{EWMA}_t+(1-a)\,\bar r^2_{1:t},\quad a=0.5$$

**2.4 Trading signal.**

$$s_t=\sigma^{imp}_t-\hat\sigma_t$$

Short a straddle if $s_t>0.01$. The two-sided variant goes long if $s_t<-0.01$. The benchmark always shorts.

**2.5 Black-Scholes straddle ($r=q=0$).**

$$d_1=\frac{\ln(S/K)+\tfrac12\sigma^2T}{\sigma\sqrt T},\quad d_2=d_1-\sigma\sqrt T$$
$$V=S\,(2N(d_1)-1)-K\,(2N(d_2)-1),\quad \Delta=2N(d_1)-1,\quad \mathcal{V}=2S\,\phi(d_1)\sqrt T$$

**2.6 Why delta-hedging isolates volatility.** For an option hedged continuously at implied vol $\sigma_{imp}$, the P&L over $dt$ is

$$d\Pi=\tfrac12\,\Gamma\,S^2\left(\sigma_{real}^2-\sigma_{imp}^2\right)dt$$

A long position profits when $\sigma_{real}>\sigma_{imp}$. Selling profits from the VRP, but loses when realised variance spikes. Over the life of the trade, the P&L is approximately $\mathcal{V}\,(\sigma_{real}-\sigma_{imp})$ in magnitude.

**2.7 Backtest P&L (long straddle, daily hedge).**

$$\text{P\&L}=|S_T-K|-V_0-\sum_{t=1}^{h}\Delta_{t-1}(S_t-S_{t-1})-\underbrace{c_{vol}\,\mathcal{V}_0}_{\text{spread}}-\underbrace{c_{h}\sum_t |\Delta_t-\Delta_{t-1}|S_t}_{\text{hedge cost}}$$

A short position takes the sign-flipped gross term, with costs always subtracted. Return is $R=\text{P\&L}/S_0$. Costs: $c_{vol}=0.5$ vol points on entry, $c_h=2$ bps per unit of hedge traded. Annualised Sharpe is $\sqrt{252/21}\cdot\bar R/s_R$ (12 trades per year).

## 3. Methodology
- Simulate 8 years (2,016 days) of daily Heston data with a full-truncation Euler scheme. The first year is a warm-up for the forecaster.
- Every 21 trading days, open a 21-day ATM straddle, hedge delta daily at entry IV, and hold to expiry.
- Evaluate the three strategies on one path (seed 7) and across 200 independent paths.

## 4. Results

| Strategy | Seed-7 Sharpe | MC mean Sharpe | MC median | Paths with Sharpe > 0 | Mean max drawdown | Mean annual return |
|---|---|---|---|---|---|---|
| Two-sided | -0.90 | 0.19 | 0.20 | 68% | -11.0% | 0.9% |
| **Short-only filtered** | 0.77 | **1.48** | 1.49 | 100% | **-4.0%** | **6.6%** |
| Always short | 1.17 | 1.29 | 1.28 | 100% | -4.7% | 4.9% |

Mean IV − forward RV on seed 7 was 2.9 vol points. Returns are measured per unit of spot notional (not levered).

**Observations**
1. **The premium is where the money comes from.** Always-short earns a positive return in every simulated world, as expected when IV is built to exceed RV.
2. **Filtering adds a little.** Skipping trades when IV is not rich versus the forecast raised the mean Sharpe from 1.29 to 1.48 and cut drawdowns. The forecast has only modest information, so the filter's value comes mostly from avoiding thin-edge trades.
3. **Buying "cheap" vol destroys value.** The two-sided strategy's long legs pay the structural premium. Its mean Sharpe fell to 0.19 and it had a 29% hit rate on seed 7. A "cheap" signal in a market with a persistent premium is usually forecast error, not an opportunity.
4. **Costs matter.** In an early diagnostic run, removing costs lifted short-straddle returns noticeably, so the entry spread is a first-order drag at monthly frequency.

## 5. Limitations
- **Circularity.** The VRP is an input to the simulation, so the positive Sharpe is partly by construction. Real-market tests need historical option-chain data (e.g. SPX options from OptionMetrics or CBOE).
- **No skew or smile.** IV is a single ATM number. Real strategies face skew, term structure and strike selection.
- **Tail risk.** Short-vol strategies have negative skew: many small gains and rare large losses (e.g. Feb 2018, March 2020). A Heston model with no jumps understates this. Add jumps (Bates model) or stress-test with historical crashes.
- **Execution.** Costs are simplified. Real spreads widen sharply in stress, exactly when short positions lose.
- **Parameter and model risk.** Hedge and forecast parameters were not optimised, but they were chosen by hand and not validated out of sample.
- **Sizing.** Returns are per unit notional with no margin, leverage or risk-based sizing.

## 6. Extensions
1. Replace EWMA with HAR-RV or GARCH(1,1): $\sigma_t^2=\omega+\alpha r_{t-1}^2+\beta\sigma_{t-1}^2$.
2. Add jumps (Bates) and test with stressed scenarios.
3. Use vega-weighted sizing and a drawdown-based risk limit.
4. Trade variance swaps or delta-hedged strangles to reduce hedge-path dependence.
5. Run on real SPX/VIX data and report out-of-sample performance.

## 7. Conclusion
Selling delta-hedged straddles when IV is rich relative to a realised-vol forecast earned a positive, stable risk-adjusted return in a simulated market with a variance risk premium. The strategy's edge comes from harvesting the premium, not from picking directional vol moves. Whether that premium persists after costs and tail events in real markets is the question a follow-up study on historical option data would have to answer.
