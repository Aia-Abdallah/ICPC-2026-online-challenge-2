#!/usr/bin/env python3
"""Random test generator for the Multi-Agent Collaboration Routing problem.

usage: python3 gen.py FAMILY SEED N > input.txt

families:
  balanced     - medium everything, loose budget
  tight_budget - budget barely above the cost of a hidden feasible order
  gain_heavy   - a few very good pairs (S large), low risk
  risk_heavy   - many risky pairs (R large), so avoiding them matters
  dag_heavy    - many precedence edges and narrow position intervals
  cost_heavy   - long outputs / expensive tokens, budget close to minimum
  loose_budget - budget 3x the cost of a feasible order (cost term almost irrelevant)
  tight_risky  - tight budget and many risky pairs
"""
import random, sys

family, seed, N = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
random.seed(seed)

L0 = random.randint(1000, 50000)
Q = [round(random.uniform(0, 100), 1) for _ in range(N)]
maxO, maxP = 3000, 50
if family == "cost_heavy":
    maxO, maxP = 50000, 10000
O = [random.randint(0, maxO) for _ in range(N)]
pin = [random.randint(1, maxP) for _ in range(N)]
pout = [random.randint(1, maxP) for _ in range(N)]

def rand_matrix(kind):
    M = [[0.0] * N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            if kind == "S_normal":
                M[i][j] = round(random.uniform(0, 100), 1)
            elif kind == "S_sparse":      # most pairs weak, some excellent
                M[i][j] = round(random.uniform(0, 100), 1) if random.random() < 0.05 else round(random.uniform(0, 10), 1)
            elif kind == "R_normal":
                M[i][j] = round(random.uniform(0, 1), 3)
            elif kind == "R_low":
                M[i][j] = round(random.uniform(0, 0.1), 3)
            elif kind == "R_high":
                M[i][j] = round(random.uniform(0.3, 1), 3)
    return M

S = rand_matrix("S_sparse" if family == "gain_heavy" else "S_normal")
R = rand_matrix("R_low" if family == "gain_heavy" else ("R_high" if family in ("risk_heavy","tight_risky") else "R_normal"))

hidden = list(range(N)); random.shuffle(hidden)       # a feasible order
hp = [0] * N
for k, a in enumerate(hidden): hp[a] = k

target_edges = min(3 * N, 5000)
if family == "dag_heavy":
    target_edges = min(10 * N, 5000)
edges = set()
tries = 0
while len(edges) < target_edges and tries < 200000:
    tries += 1
    if N < 2: break
    a, b = random.sample(range(N), 2)
    if hp[a] > hp[b]: a, b = b, a
    edges.add((a, b))

def cost(order):
    T = L0; c = 0
    for a in order:
        c += pin[a] * T + pout[a] * O[a]; T += O[a]
    return c

factor = {"tight_budget": 1.0, "cost_heavy": 1.03, "tight_risky": 1.0, "loose_budget": 3.0}.get(family, 1.3)
B = max(1, int(cost(hidden) * factor))
B = min(B, 10 ** 15)

print(N, L0, B)
for i in range(N): print(Q[i], O[i], pin[i], pout[i])
for r in S: print(*r)
for r in R: print(*r)
print(len(edges))
for a, b in edges: print(a + 1, b + 1)
for i in range(N):
    w = random.randint(0, max(0, N // 3))
    if family == "dag_heavy":
        w = random.randint(0, max(1, N // 20))
    print(max(1, hp[i] + 1 - w), min(N, hp[i] + 1 + w))
