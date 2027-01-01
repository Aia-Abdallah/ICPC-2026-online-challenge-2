#pragma GCC optimize("O3")
#include <bits/stdc++.h>
#ifdef _WIN32
struct FT_ { unsigned long lo_, hi_; };
extern "C" __declspec(dllimport) int __stdcall GetProcessTimes(void*, FT_*, FT_*, FT_*, FT_*);
extern "C" __declspec(dllimport) void* __stdcall GetCurrentProcess(void);
static double cpuSec() { FT_ c, e, k, u; GetProcessTimes(GetCurrentProcess(), &c, &e, &k, &u);
    return (double)((((unsigned long long)k.hi_ << 32) | k.lo_) + (((unsigned long long)u.hi_ << 32) | u.lo_)) * 1e-7; }
#else
static double cpuSec() { timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }
#endif
using namespace std;
#ifndef WALLCAP
#define WALLCAP 4.85
#endif
#ifndef TIMELIM
#define TIMELIM 4.75
#endif
#ifndef SEGP
#define SEGP 30
#endif
#ifndef SEGMAX
#define SEGMAX 100
#endif
#ifndef BLKP
#define BLKP 4
#endif
#ifndef BLKMAX
#define BLKMAX 3
#endif
#ifndef RUIN_EVERY
#define RUIN_EVERY 200
#endif
#ifndef RUIN_KMAX
#define RUIN_KMAX 10
#endif
#ifndef RUIN_SHARE
#define RUIN_SHARE 0.35
#endif
#ifndef PSNAP
#define PSNAP 40
#endif
#ifndef PSWAPSEG
#define PSWAPSEG 0       // % of moves that swap two adjacent segments (A B -> B A)
#endif
#ifndef SWAPSEGMAX
#define SWAPSEGMAX 60
#endif
#ifndef NSAMP
#define NSAMP 8
#endif
#ifndef KCAND
#define KCAND 8
#endif
#ifndef PEN
#define PEN 30.0
#endif
#ifndef TEMP0
#define TEMP0 0.001
#endif
#ifndef TEMP1
#define TEMP1 0.00005
#endif
#ifndef APSTART
#define APSTART 0   // 1 = start from AP-guided order
#endif
#ifndef SEED
#define SEED 712367
#endif

struct Rng { uint64_t s[4];
    explicit Rng(uint64_t seed) { for (int i = 0; i < 4; i++) { seed += 0x9e3779b97f4a7c15ULL; uint64_t z = seed; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; s[i] = z ^ (z >> 31); } }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t operator()() { uint64_t r = rotl(s[0] + s[3], 23) + s[0]; uint64_t t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return r; }
};

// ---- fast input ----
static char* ibuf; static size_t ipos = 0, ilen = 0;
static inline void skipws() { while (ipos < ilen && (unsigned char)ibuf[ipos] <= ' ') ipos++; }
static inline long long readInt() { skipws(); long long v = 0; while (ipos < ilen && ibuf[ipos] >= '0' && ibuf[ipos] <= '9') v = v * 10 + (ibuf[ipos++] - '0'); return v; }
static inline double readReal() {
    skipws(); long long ip = 0;
    while (ipos < ilen && ibuf[ipos] >= '0' && ibuf[ipos] <= '9') ip = ip * 10 + (ibuf[ipos++] - '0');
    double v = (double)ip;
    if (ipos < ilen && ibuf[ipos] == '.') { ipos++; double sc = 0.1; while (ipos < ilen && ibuf[ipos] >= '0' && ibuf[ipos] <= '9') { v += (ibuf[ipos++] - '0') * sc; sc *= 0.1; } }
    return v;
}

int N;
long long L0, B;
vector<double> Q;
vector<long long> O, pin_, pout_;
vector<float> S, R;
vector<vector<int>> outg, ing;
vector<int> lo, hi;
double Qsum = 0;
vector<int> ord_, pos_;
vector<long long> prefO, prefP;

static inline void evalOrder(const vector<int>& ord, long long& cost, double& G, double& E) {
    long long T = L0; cost = 0; G = 0; E = 0;
    for (int k = 0; k < N; k++) {
        int a = ord[k];
        cost += pin_[a] * T + pout_[a] * O[a]; T += O[a];
        if (k + 1 < N) { int b = ord[k + 1]; G += S[(size_t)a * N + b]; E += R[(size_t)a * N + b]; }
    }
}
static inline void segStats(const int* arr, int len, int prevA, int nextA, long long T,
                            long long& cost, double& G, double& E) {
    cost = 0; G = 0; E = 0;
    if (prevA >= 0) { size_t id = (size_t)prevA * N + arr[0]; G += S[id]; E += R[id]; }
    for (int i = 0; i < len; i++) {
        int a = arr[i];
        cost += pin_[a] * T + pout_[a] * O[a]; T += O[a];
        if (i + 1 < len) { size_t id = (size_t)a * N + arr[i + 1]; G += S[id]; E += R[id]; }
    }
    if (nextA >= 0) { size_t id = (size_t)arr[len - 1] * N + nextA; G += S[id]; E += R[id]; }
}
double penW = PEN;
#ifndef GAM0
#define GAM0 4.0
#endif
#ifndef GAMEND
#define GAMEND 0.7
#endif
double gam = 1.0;
static inline double objective(long long cost, double G, double E) {
    double qg = max(Qsum + G, 1e-9);
    double o = log(qg) - gam * (double)cost / (double)B - 0.002 * E;
    if (cost > B) o -= penW * ((double)(cost - B) / (double)B);
    return o;
}
static inline bool okAgent(int x, int p) {
    if (p < lo[x] || p > hi[x]) return false;
    for (int u : ing[x]) if (pos_[u] >= p) return false;
    for (int v : outg[x]) if (pos_[v] <= p) return false;
    return true;
}
static bool validOrder(const vector<int>& o, long long* costOut) {
    if ((int)o.size() != N) return false;
    vector<int> p(N, -1);
    for (int k = 0; k < N; k++) {
        int a = o[k];
        if (a < 0 || a >= N || p[a] != -1) return false;
        p[a] = k;
        if (k < lo[a] || k > hi[a]) return false;
    }
    for (int u = 0; u < N; u++) for (int v : outg[u]) if (p[u] >= p[v]) return false;
    long long T = L0, c = 0;
    for (int k = 0; k < N; k++) { int a = o[k]; c += pin_[a] * T + pout_[a] * O[a]; T += O[a]; }
    if (costOut) *costOut = c;
    return c <= B;
}

int main() {
    auto t0 = chrono::steady_clock::now();
    {   // read whole stdin
        size_t cap = 1 << 24; ibuf = (char*)malloc(cap);
        while (true) { size_t r = fread(ibuf + ilen, 1, cap - ilen, stdin); ilen += r; if (ilen < cap) break; cap *= 2; ibuf = (char*)realloc(ibuf, cap); }
    }
    N = (int)readInt(); L0 = readInt(); B = readInt();
    Q.assign(N, 0); O.assign(N, 0); pin_.assign(N, 0); pout_.assign(N, 0);
    for (int i = 0; i < N; i++) { Q[i] = readReal(); O[i] = readInt(); pin_[i] = readInt(); pout_[i] = readInt(); Qsum += Q[i]; }
    S.assign((size_t)N * N, 0); R.assign((size_t)N * N, 0);
    for (size_t i = 0; i < (size_t)N * N; i++) S[i] = (float)readReal();
    for (size_t i = 0; i < (size_t)N * N; i++) R[i] = (float)readReal();
    int M = (int)readInt();
    outg.assign(N, {}); ing.assign(N, {});
    vector<int> indeg(N, 0);
    for (int e = 0; e < M; e++) { int u = (int)readInt() - 1, v = (int)readInt() - 1; outg[u].push_back(v); ing[v].push_back(u); indeg[v]++; }
    lo.assign(N, 0); hi.assign(N, 0);
    for (int i = 0; i < N; i++) { lo[i] = (int)readInt() - 1; hi[i] = (int)readInt() - 1; }
    vector<int> l = lo, r = hi;

    auto wallEl = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    auto elapsed = [&]() { return cpuSec(); };

    // ---------- Step 1: valid initial order (EDF) ----------
    vector<int> topo, d = indeg;
    queue<int> q;
    for (int i = 0; i < N; i++) if (d[i] == 0) q.push(i);
    while (!q.empty()) { int u = q.front(); q.pop(); topo.push_back(u); for (int v : outg[u]) if (--d[v] == 0) q.push(v); }
    for (int u : topo) for (int v : outg[u]) l[v] = max(l[v], l[u] + 1);
    for (int k = N - 1; k >= 0; k--) { int u = topo[k]; for (int v : outg[u]) r[u] = min(r[u], r[v] - 1); }
    vector<bool> placed(N, false);
    vector<int> remaining = indeg;
    ord_.clear();
    for (int p = 0; p < N; p++) {
        int best = -1;
        for (int i = 0; i < N; i++) {
            if (placed[i] || remaining[i] != 0 || l[i] > p) continue;
            if (best == -1 || r[i] < r[best] || (r[i] == r[best] && O[i] < O[best])) best = i;
        }
        if (best == -1) { for (int i = 0; i < N; i++) if (!placed[i] && remaining[i] == 0) { best = i; break; } }
        placed[best] = true; ord_.push_back(best);
        for (int v : outg[best]) remaining[v]--;
    }
    pos_.assign(N, 0);
    for (int k = 0; k < N; k++) pos_[ord_[k]] = k;
    prefO.assign(N + 1, 0); prefP.assign(N + 1, 0);
    auto rebuildPref = [&]() { for (int k = 0; k < N; k++) { prefO[k + 1] = prefO[k] + O[ord_[k]]; prefP[k + 1] = prefP[k] + pin_[ord_[k]]; } };
    rebuildPref();

    // ---------- candidate lists via assignment reduced costs ----------
    vector<vector<int>> succC(N), predC(N);
    vector<int> apSucc(N, -1);
    const double RWc = 0.002 * (Qsum + 85.0 * (N - 1));
    {
        vector<char> direct((size_t)N * N, 0);
        for (int u = 0; u < N; u++) for (int v : outg[u]) direct[(size_t)u * N + v] = 1;
        auto feasPair = [&](int x, int y) {
            if (direct[(size_t)y * N + x]) return false;
            return max(l[x], l[y] - 1) <= min(r[x], r[y] - 1);
        };
        const int n = N;
        vector<double> cmat((size_t)(n + 1) * (n + 1), 0.0);
        auto C = [&](int i, int j) -> double& { return cmat[(size_t)i * (n + 1) + j]; };
        for (int i = 1; i <= n; i++) for (int j = 1; j <= n; j++) {
            int x = i - 1, y = j - 1;
            if (x == y) C(i, j) = 1e7;
            else if (!feasPair(x, y)) C(i, j) = 1e6;
            else C(i, j) = -(S[(size_t)x * N + y] - RWc * R[(size_t)x * N + y]);
        }
        vector<double> u(n + 1, 0), v(n + 1, 0);
        vector<int> p(n + 1, 0), way(n + 1, 0);
        for (int i = 1; i <= n; i++) {
            p[0] = i; int j0 = 0;
            vector<double> minv(n + 1, 1e18); vector<char> used(n + 1, 0);
            do {
                used[j0] = 1; int i0 = p[j0], j1 = 0; double delta = 1e18;
                for (int j = 1; j <= n; j++) if (!used[j]) {
                    double cur_ = C(i0, j) - u[i0] - v[j];
                    if (cur_ < minv[j]) { minv[j] = cur_; way[j] = j0; }
                    if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                }
                for (int j = 0; j <= n; j++) { if (used[j]) { u[p[j]] += delta; v[j] -= delta; } else minv[j] -= delta; }
                j0 = j1;
            } while (p[j0] != 0);
            do { int j1 = way[j0]; p[j0] = p[j1]; j0 = j1; } while (j0);
        }
        for (int j = 1; j <= n; j++) if (p[j] >= 1) apSucc[p[j] - 1] = j - 1;
        for (int x = 0; x < N; x++) {
            vector<pair<double,int>> sv, pv;
            for (int y = 0; y < N; y++) {
                if (y == x) continue;
                if (feasPair(x, y)) sv.push_back({C(x + 1, y + 1) - u[x + 1] - v[y + 1], y});
                if (feasPair(y, x)) pv.push_back({C(y + 1, x + 1) - u[y + 1] - v[x + 1], y});
            }
            int K1 = min((int)sv.size(), KCAND), K2 = min((int)pv.size(), KCAND);
            partial_sort(sv.begin(), sv.begin() + K1, sv.end());
            partial_sort(pv.begin(), pv.begin() + K2, pv.end());
            for (int i = 0; i < K1; i++) succC[x].push_back(sv[i].second);
            for (int i = 0; i < K2; i++) predC[x].push_back(pv[i].second);
            if (succC[x].empty()) succC[x].push_back((x + 1) % N);
            if (predC[x].empty()) predC[x].push_back((x + N - 1) % N);
        }
    }

    vector<int> initOrd = ord_;

    // ---------- AP-guided start: follow AP successors, EDF when a deadline is close ----------
    {
        vector<int> o; vector<char> pl(N, 0); vector<int> rem = indeg; int last = -1; bool ok = true;
        for (int ps = 0; ps < N && ok; ps++) {
            int pick = -1;
            for (int i = 0; i < N; i++) if (!pl[i] && !rem[i] && l[i] <= ps && r[i] <= ps + 2)
                if (pick < 0 || r[i] < r[pick]) pick = i;
            if (pick < 0 && last >= 0) { int s = apSucc[last]; if (s >= 0 && !pl[s] && !rem[s] && l[s] <= ps && r[s] >= ps) pick = s; }
            if (pick < 0) {
                double bw = -1e18;
                for (int i = 0; i < N; i++) if (!pl[i] && !rem[i] && l[i] <= ps && r[i] >= ps) {
                    double w = last >= 0 ? S[(size_t)last * N + i] - RWc * R[(size_t)last * N + i] : -(double)O[i];
                    if (w > bw) { bw = w; pick = i; }
                }
            }
            if (pick < 0) { ok = false; break; }
            pl[pick] = 1; o.push_back(pick); last = pick;
            for (int v : outg[pick]) rem[v]--;
        }
        if (ok && APSTART) {
            long long c1, c0; double g1, e1, g0, e0;
            bool v1 = validOrder(o, &c1);
            if (v1 || true) {
                // validity w.r.t. structure only (cost may exceed B, SA penalty handles it)
                vector<int> pp(N, -1); bool st = (int)o.size() == N;
                for (int k = 0; st && k < N; k++) { pp[o[k]] = k; if (k < lo[o[k]] || k > hi[o[k]]) st = false; }
                for (int u = 0; st && u < N; u++) for (int v : outg[u]) if (pp[u] >= pp[v]) { st = false; break; }
                if (st) {
                    evalOrder(o, c1, g1, e1); evalOrder(ord_, c0, g0, e0);
                    if (objective(c1, g1, e1) > objective(c0, g0, e0)) {
                        ord_ = o; for (int k = 0; k < N; k++) pos_[ord_[k]] = k; rebuildPref();
                    }
                }
            }
        }
    }

    // ---------- Step 2: simulated annealing ----------
    const double TIME_LIMIT = TIMELIM;
    Rng rng(getenv("SEEDENV") ? (uint64_t)strtoull(getenv("SEEDENV"), 0, 10) * 1000003ULL + SEED : (uint64_t)SEED);
    auto rnd = [&](int n) { return (int)(((unsigned __int128)rng() * (unsigned long long)n) >> 64); };
    vector<int> segTbl(4096);
    { double lg = log((double)max(2, SEGMAX - 1)); for (int i = 0; i < 4096; i++) { int dd = 1 + (int)exp(((i + 0.5) / 4096.0) * lg); segTbl[i] = max(2, dd); } }
    vector<int> distTbl(4096);
    { double lg = log((double)max(2, N - 1)); for (int i = 0; i < 4096; i++) { int dd = (int)exp(((i + 0.5) / 4096.0) * lg); distTbl[i] = max(1, dd); } }
    int ssMax = max(2, min(SWAPSEGMAX, N / 2));
    vector<int> ssTbl(4096);
    { double lg = log((double)ssMax); for (int i = 0; i < 4096; i++) { int dd = (int)exp(((i + 0.5) / 4096.0) * lg); ssTbl[i] = max(1, dd); } }

    long long cost; double curG, curE;
    evalOrder(ord_, cost, curG, curE);
    double cur = objective(cost, curG, curE);

    vector<int> bestFeasible, minCostOrd = ord_;
    double bestObj = -1e18;
    long long minCost = cost;
    if (cost <= B) { bestFeasible = ord_; bestObj = cur; }
    { long long ci; if (validOrder(initOrd, &ci)) { double g_, e_; long long c_; evalOrder(initOrd, c_, g_, e_); double ob = objective(c_, g_, e_); if (ob > bestObj) { bestObj = ob; bestFeasible = initOrd; } } }

    long long iters = 0, accepted = 0, ruinTried = 0, ruinFail = 0, ruinAcc = 0;
    if (N >= 2) {
        double temp = TEMP0;
        vector<int> buf(N + 4);
        vector<char> isRem(N, 0);
        vector<int> rp, removed, seq, posS(N), pn(N);
        vector<long long> pref, suf;
        rp.reserve(16); removed.reserve(16); seq.reserve(N + 2); pref.reserve(N + 2); suf.reserve(N + 2);
        double rrTime = 0, elLast = 0, nextBoost = 0.2 * TIME_LIMIT;

        auto ruin = [&](double temp) {
            ruinTried++;
            int k = 2 + rnd(RUIN_KMAX - 1);
            if (k > N / 2) k = N / 2;
            if (k < 2) return;
            fill(isRem.begin(), isRem.end(), 0);
            rp.clear();
            if (rnd(2) == 0) {
                int w = min(N, max(k + 2, 4 * k));
                int c = rnd(N - w + 1);
                while ((int)rp.size() < k) { int p = c + rnd(w); if (!isRem[p]) { isRem[p] = 1; rp.push_back(p); } }
            } else {
                while ((int)rp.size() < k) { int p = rnd(N); if (!isRem[p]) { isRem[p] = 1; rp.push_back(p); } }
            }
            sort(rp.begin(), rp.end());
            removed.clear();
            for (int p : rp) removed.push_back(ord_[p]);
            seq.clear();
            for (int p = 0; p < N; p++) if (!isRem[p]) seq.push_back(ord_[p]);
            long long cs = 0; double Gs = 0, Es = 0;
            {
                long long T = L0;
                int m0 = (int)seq.size();
                pref.resize(m0 + 1); suf.resize(m0 + 1);
                pref[0] = 0; suf[m0] = 0;
                fill(posS.begin(), posS.end(), -1);
                for (int i = 0; i < m0; i++) {
                    int a = seq[i];
                    posS[a] = i;
                    pref[i + 1] = pref[i] + O[a];
                    cs += pin_[a] * T + pout_[a] * O[a]; T += O[a];
                    if (i + 1 < m0) { size_t id = (size_t)a * N + seq[i + 1]; Gs += S[id]; Es += R[id]; }
                }
                for (int i = m0 - 1; i >= 0; i--) suf[i] = suf[i + 1] + pin_[seq[i]];
            }
            const double invB = 1.0 / (double)B;
            for (size_t j = 0; j < removed.size(); j++) {
                int x = removed[j];
                int m = (int)seq.size();
                int lowIdx = 0, highIdx = m;
                for (int u : ing[x])  if (posS[u] >= 0) lowIdx  = max(lowIdx,  posS[u] + 1);
                for (int v : outg[x]) if (posS[v] >= 0) highIdx = min(highIdx, posS[v]);
                int hiLim = min(highIdx, hi[x]);
                int remainingAfter = (int)removed.size() - (int)j - 1;
                int loLim = max(lowIdx, lo[x] - remainingAfter);
                int bestI = -1; double bestV = -1e18; long long bC = 0; double bG = 0, bE = 0;
                const double baseQG = max(Qsum + Gs, 1e-9);
                const double invBaseQG = 1.0 / baseQG;
                const double logBase = log(baseQG);
                const long long ox = O[x], px = pin_[x], cFixed = pout_[x] * ox;
                const int* sq = seq.data();
                const size_t xRow = (size_t)x * N;
                for (int i = loLim; i <= hiLim; i++) {
                    long long dC = px * (L0 + pref[i]) + cFixed + ox * suf[i];
                    double dG = 0, dE = 0;
                    if (i > 0) {
                        int pr = sq[i - 1];
                        size_t id1 = (size_t)pr * N + x;
                        dG += S[id1]; dE += R[id1];
                        if (i < m) {
                            int nx = sq[i];
                            size_t id2 = xRow + nx;
                            size_t id3 = (size_t)pr * N + nx;
                            dG += S[id2] - S[id3];
                            dE += R[id2] - R[id3];
                        }
                    } else if (i < m) {
                        size_t id2 = xRow + sq[i];
                        dG += S[id2]; dE += R[id2];
                    }
                    long long nc = cs + dC;
                    double xg = dG * invBaseQG;
                    double v = logBase + xg - 0.5 * xg * xg - gam * (double)nc * invB - 0.002 * (Es + dE);
                    if (nc > B) v -= penW * ((double)(nc - B) * invB);
                    if (v > bestV) { bestV = v; bestI = i; bC = dC; bG = dG; bE = dE; }
                }
                if (bestI < 0) { ruinFail++; return; }
                seq.insert(seq.begin() + bestI, x);
                pref.push_back(0); suf.push_back(0);
                for (int i = m; i >= bestI; i--) {
                    if (i < m) posS[seq[i + 1]] = i + 1;
                    pref[i + 1] = pref[i] + ox;
                }
                posS[x] = bestI;
                for (int i = m + 1; i > bestI; i--) suf[i] = suf[i - 1];
                for (int i = bestI; i >= 0; i--) suf[i] += px;
                cs += bC; Gs += bG; Es += bE;
            }
            for (int i = 0; i < N; i++) {
                int w = seq[i];
                if (i < lo[w] || i > hi[w]) { ruinFail++; return; }
                pn[w] = i;
            }
            for (int x : removed) {
                for (int u : ing[x])  if (pn[u] >= pn[x]) { ruinFail++; return; }
                for (int v : outg[x]) if (pn[v] <= pn[x]) { ruinFail++; return; }
            }
            double nobj = objective(cs, Gs, Es);
            double delta = nobj - cur;
            bool accept = delta >= 0 || exp(delta / temp) > (double)(rng() >> 11) / 9007199254740992.0;
            if (!accept) return;
            ruinAcc++; accepted++;
            ord_ = seq;
            for (int i = 0; i < N; i++) pos_[ord_[i]] = i;
            rebuildPref();
            cost = cs; curG = Gs; curE = Es; cur = nobj;
            if (cost < minCost) { minCost = cost; minCostOrd = ord_; }
            if (cost <= B) { const double tv = cur + (gam - 1.0) * (double)cost / (double)B; if (tv > bestObj) { bestObj = tv; bestFeasible = ord_; } }
        };

        while (true) {
            if ((iters & 255) == 0) {
                double el = elapsed();
                elLast = el;
                if (el > (TIME_LIMIT - 0.15) || wallEl() > WALLCAP) break;
                if (bestFeasible.empty() && el > nextBoost && penW < 1e6) {
                    penW *= 4; nextBoost = el + 0.1 * TIME_LIMIT;
                    cur = objective(cost, curG, curE);
                }
                temp = TEMP0 * pow((double)TEMP1 / TEMP0, el / TIME_LIMIT);
                gam = GAM0 + (1.0 - GAM0) * min(1.0, el / (GAMEND * TIME_LIMIT));
                cur = objective(cost, curG, curE);
            }
            iters++;
#if RUIN_EVERY > 0
            if (N >= 8 && iters % RUIN_EVERY == 0) {
                if (rrTime <= RUIN_SHARE * elLast + 0.003) {
                    auto rs = chrono::steady_clock::now();
                    ruin(temp);
                    rrTime += chrono::duration<double>(chrono::steady_clock::now() - rs).count();
                }
                continue;
            }
#endif
            // ----- choose a move -----
            bool segSwap = (N >= 6 && PSWAPSEG > 0 && rnd(100) < PSWAPSEG);
            bool isSwap = false, snap = false;
            int a = 0, b = 0, len = 1, mn, mx;
            int dist = distTbl[rng() >> 52];
            int la = 0, lb = 0;
            if (segSwap) {
                // swap adjacent blocks A=[i,i+la) and C=[i+la,i+la+lb)  ->  C A
                la = ssTbl[rng() >> 52]; lb = ssTbl[rng() >> 52];
                if (la + lb > N) continue;
                int i0 = rnd(N - la - lb + 1);
                mn = i0; mx = i0 + la + lb - 1;
            } else {
                isSwap = (rng() & 1);
                snap = (PSNAP > 0 && N >= 3 && rnd(100) < PSNAP);
                if (snap) isSwap = false;
                if (isSwap) {
                    a = rnd(N);
                    b = (rng() & 1) ? a + dist : a - dist;
                    if (b < 0 || b >= N) continue;
                    mn = min(a, b); mx = max(a, b);
                } else if (snap) {
                    int x = rnd(N), y;
                    bool after = (rng() & 1);
                    {
                        const vector<int>& c = after ? succC[x] : predC[x];
                        const int m = (int)c.size();
                        const int t = pos_[x] + (after ? 1 : -1);   // where y will land
                        y = -1;
                        for (int tr = 0; tr < 4; tr++) {
                            int z = c[min(rnd(m), rnd(m))];          // bias to best-ranked
                            if (t >= lo[z] && t <= hi[z]) { y = z; break; }
                        }
                        if (y < 0) continue;
                    }
                    int px = pos_[x], py = pos_[y];
                    len = 1; a = py;
                    if (SEGP > 0 && N > 8 && rnd(100) < SEGP) {
                        double bestW = 1e18; int bl = 1;
                        for (int t = 0; t < NSAMP; t++) {
                            int ll = segTbl[rng() >> 52];
                            int st = after ? py : py - ll + 1;
                            if (st < 0 || st + ll > N || ll > N - 1) continue;
                            if (px >= st && px < st + ll) continue;
                            double w;
                            if (after) { if (st + ll >= N) w = -1e9; else { size_t id = (size_t)ord_[st + ll - 1] * N + ord_[st + ll]; w = S[id] - 134.0 * R[id]; } }
                            else       { if (st == 0) w = -1e9; else { size_t id = (size_t)ord_[st - 1] * N + ord_[st]; w = S[id] - 134.0 * R[id]; } }
                            if (w < bestW) { bestW = w; bl = ll; }
                        }
                        len = bl;
                        a = after ? py : py - len + 1;
                    }
                    if (len == 1 && px == py) continue;
                    if (len > 1 && px >= a && px < a + len) continue;
                    bool xAfter = px > a + len - 1;
                    if (after) b = xAfter ? px - len + 1 : px + 1;
                    else       b = xAfter ? px - len : px;
                    if (b < 0 || b > N - len || b == a) continue;
                    if (len == 1 && (b < lo[y] || b > hi[y])) continue;
                    mn = min(a, b); mx = max(a, b) + len - 1;
                } else {
                    if (rnd(BLKP) == 0) len = 1 + rnd(BLKMAX);
                    if (len > N - 1) len = 1;
                    a = rnd(N - len + 1);
                    b = (rng() & 1) ? a + dist : a - dist;
                    if (b < 0 || b > N - len || b == a) continue;
                    mn = min(a, b); mx = max(a, b) + len - 1;
                }
            }
            int L = mx - mn + 1;

            // ----- O(1) pre-evaluation (not for segment swap) -----
            bool preAcc = false;
            long long preCost = 0; double preG = 0, preE = 0;
            if (!segSwap) {
                if (isSwap) {
                    int xi = ord_[mn], yj = ord_[mx];
                    if (mx < lo[xi] || mx > hi[xi] || mn < lo[yj] || mn > hi[yj]) continue;
                } else {
                    int s0 = ord_[a], sl = ord_[a + len - 1];
                    if (b < lo[s0] || b > hi[s0] || b + len - 1 < lo[sl] || b + len - 1 > hi[sl]) continue;
                }
                long long dC; double dG = 0, dE = 0;
                auto ed = [&](int u, int v, int sg) { size_t id = (size_t)u * N + v; dG += sg * S[id]; dE += sg * R[id]; };
                if (!isSwap) {
                    int s0 = ord_[a], sl = ord_[a + len - 1];
                    long long sumOs = prefO[a + len] - prefO[a], sumPs = prefP[a + len] - prefP[a], sumPD, sumOD;
                    if (a < b) { sumPD = prefP[b + len] - prefP[a + len]; sumOD = prefO[b + len] - prefO[a + len]; dC = -sumOs * sumPD + sumPs * sumOD; }
                    else       { sumPD = prefP[a] - prefP[b];             sumOD = prefO[a] - prefO[b];             dC =  sumOs * sumPD - sumPs * sumOD; }
                    int pa = a > 0 ? ord_[a - 1] : -1, na = a + len < N ? ord_[a + len] : -1;
                    if (pa >= 0) ed(pa, s0, -1);
                    if (na >= 0) ed(sl, na, -1);
                    if (pa >= 0 && na >= 0) ed(pa, na, +1);
                    int u, v;
                    if (a < b) { u = ord_[b + len - 1]; v = b + len < N ? ord_[b + len] : -1; }
                    else       { u = b > 0 ? ord_[b - 1] : -1; v = ord_[b]; }
                    if (u >= 0 && v >= 0) ed(u, v, -1);
                    if (u >= 0) ed(u, s0, +1);
                    if (v >= 0) ed(sl, v, +1);
                } else {
                    int i = mn, j = mx, x = ord_[i], y = ord_[j];
                    long long Ti = L0 + prefO[i], Tj = L0 + prefO[j];
                    dC = pin_[y] * Ti + pin_[x] * (Tj + O[y] - O[x])
                       - pin_[x] * Ti - pin_[y] * Tj
                       + (O[y] - O[x]) * (prefP[j] - prefP[i + 1]);
                    int p = i > 0 ? ord_[i - 1] : -1, n = j < N - 1 ? ord_[j + 1] : -1;
                    if (j == i + 1) {
                        if (p >= 0) { ed(p, x, -1); ed(p, y, +1); }
                        ed(x, y, -1); ed(y, x, +1);
                        if (n >= 0) { ed(y, n, -1); ed(x, n, +1); }
                    } else {
                        int m1 = ord_[i + 1], m2 = ord_[j - 1];
                        if (p >= 0) { ed(p, x, -1); ed(p, y, +1); }
                        ed(x, m1, -1); ed(y, m1, +1);
                        ed(m2, y, -1); ed(m2, x, +1);
                        if (n >= 0) { ed(y, n, -1); ed(x, n, +1); }
                    }
                }
                preCost = cost + dC; preG = curG + dG; preE = curE + dE;
                double xg = dG / (Qsum + curG);
                double delta0 = xg - 0.5 * xg * xg + xg * xg * xg * (1.0 / 3.0) - xg * xg * xg * xg * 0.25
                              - gam * (double)dC / (double)B - 0.002 * dE;
                if (preCost > B) delta0 -= penW * ((double)(preCost - B) / (double)B);
                if (cost > B) delta0 += penW * ((double)(cost - B) / (double)B);
                if (!(delta0 >= 0 || (delta0 > -25.0 * temp && exp(delta0 / temp) > (double)(rng() >> 11) / 9007199254740992.0))) continue;
                preAcc = true;
            }

            // ----- apply -----
            if (isSwap && !segSwap) {
                int x = ord_[mn], y = ord_[mx];
                swap(ord_[mn], ord_[mx]);
                pos_[y] = mn; pos_[x] = mx;
                if (!okAgent(y, mn) || !okAgent(x, mx)) {
                    swap(ord_[mn], ord_[mx]);
                    pos_[x] = mn; pos_[y] = mx;
                    continue;
                }
            } else {
                memcpy(buf.data(), ord_.data() + mn, L * sizeof(int));
                if (segSwap) {
                    rotate(ord_.begin() + mn, ord_.begin() + mn + la, ord_.begin() + mn + la + lb);
                } else if (a < b) {
                    rotate(ord_.begin() + a, ord_.begin() + a + len, ord_.begin() + b + len);
                } else {
                    rotate(ord_.begin() + b, ord_.begin() + a, ord_.begin() + a + len);
                }
                for (int k = mn; k <= mx; k++) pos_[ord_[k]] = k;
                bool valid = true;
                if (segSwap) {
                    for (int k = mn; valid && k <= mx; k++) valid = okAgent(ord_[k], k);
                } else {
                    for (int k = mn; k <= mx; k++) { int w = ord_[k]; if (k < lo[w] || k > hi[w]) { valid = false; break; } }
                    for (int k = b; valid && k < b + len; k++) valid = okAgent(ord_[k], k);
                }
                if (!valid) {
                    for (int k = 0; k < L; k++) { ord_[mn + k] = buf[k]; pos_[buf[k]] = mn + k; }
                    continue;
                }
            }

            // ----- incremental evaluation -----
            long long newCost; double newG, newE, nobj; bool accept;
            if (preAcc) {
                newCost = preCost; newG = preG; newE = preE;
                nobj = objective(newCost, newG, newE);
                accept = true;
            } else {
                int prevA = mn > 0 ? ord_[mn - 1] : -1;
                int nextA = mx < N - 1 ? ord_[mx + 1] : -1;
                long long T0 = L0 + prefO[mn];
                long long oc, nc; double oG, oE, nG, nE;
                segStats(buf.data(), L, prevA, nextA, T0, oc, oG, oE);
                segStats(ord_.data() + mn, L, prevA, nextA, T0, nc, nG, nE);
                newCost = cost + nc - oc;
                newG = curG + nG - oG; newE = curE + nE - oE;
                nobj = objective(newCost, newG, newE);
                double delta = nobj - cur;
                accept = delta >= 0 || exp(delta / temp) > (double)(rng() >> 11) / 9007199254740992.0;
            }
            if (accept) {
                accepted++;
                cost = newCost; curG = newG; curE = newE; cur = nobj;
                for (int k = mn + 1; k <= mx; k++) { prefO[k] = prefO[k - 1] + O[ord_[k - 1]]; prefP[k] = prefP[k - 1] + pin_[ord_[k - 1]]; }
                if (cost < minCost) { minCost = cost; minCostOrd = ord_; }
                if (cost <= B) { const double tv = cur + (gam - 1.0) * (double)cost / (double)B; if (tv > bestObj) { bestObj = tv; bestFeasible = ord_; } }
                if ((accepted & 0xFFFF) == 0) { evalOrder(ord_, cost, curG, curE); cur = objective(cost, curG, curE); }
            } else {
                for (int k = 0; k < L; k++) { ord_[mn + k] = buf[k]; pos_[buf[k]] = mn + k; }
            }
        }
    }
#ifdef DEBUG
    fprintf(stderr, "iters %lld acc %lld ruin %lld/%lld/%lld\n", iters, accepted, ruinTried, ruinFail, ruinAcc);
#endif
    if (!bestFeasible.empty() && N >= 10 && elapsed() < TIME_LIMIT && wallEl() < WALLCAP) {
        ord_ = bestFeasible;
        evalOrder(ord_, cost, curG, curE);
        double curTrue = log(max(1e-12, Qsum + curG)) - (double)cost / (double)B - 0.002 * curE;
        const int K = 10;
        const int FULL = (1 << K) - 1;
        vector<double> dp(1 << K);
        vector<int8_t> par(1 << K);
        vector<long long> sumO(1 << K, 0);
        int predM[10];
        double wMat[10][10], wIn[10], wOut[10];
        for (int pass = 0; pass < 4; pass++) {
            if (elapsed() > TIME_LIMIT || wallEl() > WALLCAP) break;
            bool improved = false;
            int offset = (pass & 1) ? 2 : 0;
            for (int l = offset; l + K <= N; l += 5) {
            if (elapsed() > TIME_LIMIT || wallEl() > WALLCAP) break;
            double invQG = 1.0 / max(1e-12, Qsum + curG);
            double invB = 1.0 / (double)B;
            long long T0 = L0;
            for (int i = 0; i < l; i++) T0 += O[ord_[i]];
            for (int i = 0; i < K; i++) {
                predM[i] = 0;
                int u = ord_[l + i];
                for (int j = 0; j < K; j++) {
                    if (i == j) continue;
                    int v = ord_[l + j];
                    for (int p : ing[u]) if (p == v) predM[i] |= (1 << j);
                    size_t id = (size_t)v * N + u;
                    wMat[j][i] = (double)S[id] * invQG - 0.002 * (double)R[id];
                }
                if (l > 0) {
                    size_t id = (size_t)ord_[l - 1] * N + u;
                    wIn[i] = (double)S[id] * invQG - 0.002 * (double)R[id];
                } else wIn[i] = 0.0;
                if (l + K < N) {
                    size_t id = (size_t)u * N + ord_[l + K];
                    wOut[i] = (double)S[id] * invQG - 0.002 * (double)R[id];
                } else wOut[i] = 0.0;
            }
            sumO[0] = T0;
            for (int m = 1; m <= FULL; m++) {
                int lsb = __builtin_ctz(m);
                sumO[m] = sumO[m ^ (1 << lsb)] + O[ord_[l + lsb]];
            }
            int S_SZ = (1 << K) * K;
            vector<double> f(S_SZ, -1e18);
            vector<int8_t> prv(S_SZ, -1);
            for (int i = 0; i < K; i++) {
                if (predM[i] == 0 && lo[ord_[l + i]] <= l && l <= hi[ord_[l + i]]) {
                    f[(1 << i) * K + i] = wIn[i] - (double)pin_[ord_[l + i]] * (double)T0 * invB;
                }
            }
            for (int m = 1; m < FULL; m++) {
                int cnt = __builtin_popcount(m);
                int pos = l + cnt;
                double tCur = (double)sumO[m];
                for (int last = 0; last < K; last++) {
                    if (!(m & (1 << last))) continue;
                    double val = f[m * K + last];
                    if (val < -1e17) continue;
                    for (int nxt = 0; nxt < K; nxt++) {
                        if (m & (1 << nxt)) continue;
                        if ((predM[nxt] & m) != predM[nxt]) continue;
                        int u = ord_[l + nxt];
                        if (pos < lo[u] || pos > hi[u]) continue;
                        int nm = m | (1 << nxt);
                        double nv = val + wMat[last][nxt] - (double)pin_[u] * tCur * invB;
                        if (nm == FULL) nv += wOut[nxt];
                        if (nv > f[nm * K + nxt]) {
                            f[nm * K + nxt] = nv;
                            prv[nm * K + nxt] = (int8_t)last;
                        }
                    }
                }
            }
            int bestLast = -1; double bestVal = -1e17;
            for (int last = 0; last < K; last++) {
                if (f[FULL * K + last] > bestVal) { bestVal = f[FULL * K + last]; bestLast = last; }
            }
            if (bestLast != -1) {
                int cand[10], curM = FULL, curL = bestLast;
                for (int idx = K - 1; idx >= 0; idx--) {
                    cand[idx] = ord_[l + curL];
                    int pL = prv[curM * K + curL];
                    curM ^= (1 << curL);
                    curL = pL;
                }
                vector<int> bak(ord_.begin() + l, ord_.begin() + l + K);
                for (int i = 0; i < K; i++) ord_[l + i] = cand[i];
                long long nc; double nG, nE;
                evalOrder(ord_, nc, nG, nE);
                double nTrue = log(max(1e-12, Qsum + nG)) - (double)nc / (double)B - 0.002 * nE;
                if (nc <= B && nTrue > curTrue + 1e-12) {
                    curTrue = nTrue; cost = nc; curG = nG; curE = nE;
                    bestFeasible = ord_;
                    improved = true;
                } else {
                    for (int i = 0; i < K; i++) ord_[l + i] = bak[i];
                }
            }
        }
            if (!improved) break;
        }
    }
    const vector<int>* cands[3] = {&bestFeasible, &minCostOrd, &initOrd};
    const vector<int>* ansP = nullptr;
    for (int c = 0; c < 3 && !ansP; c++) { if (cands[c]->empty()) continue; long long cc; if (validOrder(*cands[c], &cc)) ansP = cands[c]; }
    if (!ansP) ansP = &minCostOrd;
    const vector<int>& ans = *ansP;
    for (int i = 0; i < N; i++) printf("%d%c", ans[i] + 1, i + 1 < N ? ' ' : '\n');
    return 0;
}
