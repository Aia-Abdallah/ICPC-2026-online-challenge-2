# ICPC 2026 Online Challenge 2 — Multi-Agent Collaboration Routing

Solution and 10+ day optimization journey for **Problem A: Multi-Agent Collaboration Routing** (Codeforces / ICPC 2026 Online Challenge 2 powered by Huawei).

## Final Result
- **Codeforces Score:** **`897.42`** (up from `~796.7` initial baseline — **+100+ points** improvement)
- **System Testing:** All 25 tests `OK`, max execution time `4609 ms` (limit: `5000 ms`), memory `12–16 MB`

---

## Problem Challenges
- **Scale & Time Limit:** Up to `N = 500` agents under a strict `5.0s` CPU/wall time limit.
- **Tight Feasibility Constraints:**
  - Precedence DAG (`u -> v` requires `pos(u) < pos(v)`).
  - Per-agent position intervals (`lo[i] <= pos(i) <= hi[i]`).
  - Hard token-cost budget (`Cost <= B`), where `Cost` couples every prefix of agents (`pin[a] * T_k`).
- **Non-linear Objective:** `log(Qsum + G) - Cost / B - 0.002 * E`, balancing collaboration gain `G`, quadratic-like prefix cost, and error-propagation risk `E`.

---

## 10+ Day Iterative Optimization Journey

### Phase 1: Feasibility, `O(1)` Incremental SA & AP Candidates
- **Topological Interval Tightening + EDF:** Propagated `[lo, hi]` bounds over the DAG and built valid initial permutations via Earliest Deadline First (EDF).
- **Assignment Problem (AP) Reduced-Cost Candidates:** Solved an `N x N` Hungarian assignment on `S - lambda * R` to build `succC` / `predC` candidate lists for guided `snap` moves.
- **`O(1)` Pre-evaluation:** Computed exact `dC`, `dG`, `dE` and Taylor-expanded `d(log(Qsum + G))` in `O(1)` before applying moves, using log-uniform move distances.

### Phase 2: Window-Aware Moves & Cost-Weight Scheduling
- **Window-Aware Snap (`wsnap`):** Previously ~93% of `snap` proposals failed `[lo, hi]` checks. Sampling candidates that fit the target window pushed the Codeforces score to **`895.727`**.
- **Cost-Weight Schedule (`gam`):** Starting Simulated Annealing with a higher token-cost weight (`GAM0 = 4.0`) and decaying linearly to `1.0` over 70% of the time budget—while tracking `bestFeasible` under the **exact** objective—pushed the score to **`896.531`**.

### Phase 3: What We Tested & Rejected (Data-Driven Filtering)
Every idea was benchmarked locally against the champion before touching Codeforces:
- **Beam Search + SA (`beam_fast_v2`):** Reached `BEAMW = 20000` in ~3.0s, but starved SA polish time on `N = 500`.
- **EAX-style Crossover & Multi-Start SA (3x1.5s):** 1.5s per restart was too short for `N = 500` SA to converge (`AVG5 = 33.2909` vs `33.4270`).
- **Late Acceptance Hill Climbing (LAHC):** Underperformed SA (`AVG5 = 32.5990` vs `33.2391`) due to shifting `gam` scales.
- **Neighborhood Tweaks (`or3_move`, `4-opt`, `Dynasearch`, `focused swap/insert`, `Step 3` polish):** Either found 0 improving moves after SA or stole time from stronger operators.

### Phase 4: Breakthrough — Multi-Pass Exact Bitmask DP (`K = 10`)
- **Idea:** In the final `0.15s`, run overlapping `K = 10` Held-Karp Bitmask DP passes (`step = 5`, alternating offsets) over the best feasible SA solution.
- **Why it worked:** Single-agent swaps and 1-opt relocations cannot escape 10-agent local optima, whereas Bitmask DP finds the **exact optimal permutation** inside each 10-agent window while respecting all precedence and `[lo, hi]` constraints.
- **Impact:** Won **5/5** local benchmark tests (`AVG5: 33.2391 -> 33.4270`, **+0.188/test**) and achieved our final **`897.42`** on Codeforces.

---

## Repository Structure
- `src/solution_dp2.cpp` — Final submission (`SA + wsnap + gam + Multi-pass Bitmask DP`).
- `src/solution_best.cpp` — Baseline SA submission (`v28_gam`) prior to Bitmask DP.
- `tools/gen.py` — Local test generator.
