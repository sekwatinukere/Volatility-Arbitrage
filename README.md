# Volatility-Arbitrage

Core Premise: Implied volatility (IV) systematically prices higher than realized volatility (RV). This gap is the Variance Risk Premium (VRP). The goal is to isolate and harvest this spread via delta-hedged options.
Mechanism: Every 21 trading days (1 month), the model prices an At-The-Money (ATM) straddle. It compares market IV against a forecasted RV (EWMA + long-run mean). Deltas are hedged daily, and realistic trading costs (entry spread + delta-rebalancing fees) are deducted.
Key Findings (200 Monte Carlo Simulations, 8-year paths):
Shorting vol pays: An unfiltered "Always-Short" approach generates an average Sharpe of 1.29.
Filtering improves the edge: Skipping trades when the premium is thin (
s
t
≤
1
%
 vol
s 
t
​
 ≤1% vol
) raises the Sharpe to 1.48 and decreases maximum drawdown from -4.7% to -4.0%.
Buying "cheap" vol is a trap: The two-sided strategy (which buys vol when IV seems low) drops to a 0.19 Sharpe. In a market with a structural premium, an apparent "cheapness" is almost always forecast error rather than a real buying opportunity.
Crucial Caveat: The VRP was injected directly into the Heston model parameters (
π
=
12
%
π=12%
). Real-world deployment faces jump risks (crashes), surface skew/smiles, and widening bid-ask spreads during stress.
