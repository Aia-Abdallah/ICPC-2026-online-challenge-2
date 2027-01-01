# ICPC 2026 Online Challenge 2 — Multi-Agent Collaboration Routing

Solution for **Problem A: Multi-Agent Collaboration Routing** (Codeforces / ICPC 2026 Online Challenge 2 powered by Huawei).

## Final Result
- **Codeforces Score:** `897.42` (all 25 tests `OK`, max time `4609 ms`, memory `12–16 MB`)

## Approach
1. **Feasible Initial Ordering (EDF + AP-guided):**
   - Tightens position intervals `[lo, hi]` using topological propagation on the precedence DAG.
   - Builds a valid initial permutation via Earliest Deadline First (EDF) and Assignment Problem (AP) reduced-cost candidate lists.
2. **Simulated Annealing (SA):**
   - **Moves:** single-agent swaps, small block relocations, and **window-aware snap (`wsnap`)** moves guided by AP reduced-cost successor/predecessor lists.
   - **O(1) Pre-evaluation:** incremental cost, gain, and risk updates with log-uniform move distances.
   - **Cost-Weight Schedule (`gam`):** starts with higher token-cost weight (`GAM0 = 4.0`) and decays linearly to `1.0` over 70% of the time budget, while tracking the best feasible solution under the exact objective.
   - **Ruin & Recreate:** periodic removal and greedy reinsertion of 2–10 agents.
3. **Multi-Pass Exact Bitmask DP Polish (`K = 10`):**
   - Runs overlapping `K = 10` Held-Karp bitmask DP passes over the best feasible SA solution in the final `0.15s`, optimizing exact window orderings while respecting precedence and `[lo, hi]` constraints.

## Repository Structure
- `src/solution_dp2.cpp` — Final submission (`SA + wsnap + gam + Multi-pass Bitmask DP`).
- `src/solution_best.cpp` — Baseline SA submission (`v28_gam`) prior to Bitmask DP.
- `tools/gen.py` — Local test generator.
