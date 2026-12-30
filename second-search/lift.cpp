// lift.cpp: all CW(n, s^2) with gcd(n,s)=1, fixed by the multipliers M, by lifting
// solutions mod d/p to solutions mod d along the divisors d of n.
//
// usage: lift [--threads T] [--budget LEAVES] < cases      (each input line: n s)
//
// M = intersection over primes p|s of <p mod n>. Every CW has, up to sign, one translate
// with sum s and sum(i*a_i)=0 (mod n); it is fixed by M. Those are what is counted.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <string>
#include <thread>
#include <vector>
#ifdef _WIN32
#include <windows.h>
#endif
using namespace std;
typedef vector<int> Vec;  // one value per residue mod d

static int THREADS = 12;
static double BUDGET = 2e10;

static void die(const char *m) { fprintf(stderr, "BUG: %s\n", m); exit(2); }

static vector<int> primes_of(int x) {
    vector<int> r;
    for (int p = 2; p * p <= x; p++)
        if (x % p == 0) { r.push_back(p); while (x % p == 0) x /= p; }
    if (x > 1) r.push_back(x);
    return r;
}

static vector<int> multipliers(int n, int s) {
    vector<int> M;
    bool first = true;
    for (int p : primes_of(s)) {
        set<int> g;
        for (long long t = 1; !g.count((int)t); t = t * p % n) g.insert((int)t);
        if (first) { M.assign(g.begin(), g.end()); first = false; }
        else { vector<int> m; for (int t : M) if (g.count(t)) m.push_back(t); M = m; }
    }
    return M;
}

struct Level {
    int d;
    vector<int> orb;                 // residue -> orbit id
    vector<vector<int>> orbits;
    vector<int> units;               // representatives of (Z/d)* / M
    vector<int> shifts;              // one nonzero shift per orbit of <M,-1>
};

static Level make_level(int d, const vector<int> &M) {
    Level L; L.d = d;
    L.orb.assign(d, -1);
    for (int i = 0; i < d; i++) {
        if (L.orb[i] >= 0) continue;
        vector<int> o;
        for (int t : M) {
            int j = (long long)t * i % d;
            if (L.orb[j] < 0) { L.orb[j] = L.orbits.size(); o.push_back(j); }
        }
        L.orbits.push_back(o);
    }
    vector<char> seen(d, 0);
    for (int u = 0; u < d; u++) {
        if (gcd(u, d) != 1 || seen[u]) continue;
        L.units.push_back(u);
        for (int t : M) seen[(long long)t * u % d] = 1;
    }
    vector<char> done(d, 0);
    done[0] = 1;
    for (int i = 1; i < d; i++) {
        if (done[i]) continue;
        L.shifts.push_back(i);
        for (int j : L.orbits[L.orb[i]]) { done[j] = 1; done[(d - j) % d] = 1; }
    }
    return L;
}

static Vec apply_unit(const Vec &b, int u) {
    int d = b.size();
    Vec r(d);
    for (int i = 0; i < d; i++) r[(long long)u * i % d] = b[i];
    return r;
}
static Vec canonical(const Level &L, const Vec &b) {
    Vec best = b;
    for (int u : L.units) { Vec r = apply_unit(b, u); if (r < best) best = r; }
    return best;
}
static Vec fold(const Vec &b, int m) {
    Vec r(m, 0);
    for (int i = 0; i < (int)b.size(); i++) r[i % m] += b[i];
    return r;
}

// The lifting problem from one parent solution: variables are the orbits mod d.
struct Var { int orbit, size, w, grp, sig; bool last; };
struct Problem {
    vector<Var> v;
    vector<int> target;              // per group: the parent's value
    int R, K;                        // residual range [-R,R], norm 0..K
    int c;                           // bound on |x|
    vector<vector<double>> cnt;      // doubles: whole numbers stay exact below 2^53       // cnt[i][(r+R)*(K+1)+N]: completions from variable i
    double total;
    inline double at(int i, int r, int N) const {
        if (r < -R || r > R) return 0;
        return cnt[i][(size_t)(r + R) * (K + 1) + N];
    }
};

static Problem build(const Level &L, const Level &P, const Vec &parent, int n, int k) {
    Problem q;
    int d = L.d, m = P.d, p = d / m;
    q.K = k; q.c = n / d;
    vector<vector<int>> groups(P.orbits.size());
    for (int o = 0; o < (int)L.orbits.size(); o++) groups[P.orb[L.orbits[o][0] % m]].push_back(o);
    q.R = 1;
    for (int g = 0; g < (int)groups.size(); g++) {
        if (groups[g].empty()) die("empty group");
        int O = P.orbits[g].size();
        q.target.push_back(parent[P.orbits[g][0]]);
        int bound = min(k, (int)sqrt((double)k * p / O) + 1);
        q.R = max(q.R, max(bound, abs(q.target.back())));
        // big orbits first
        sort(groups[g].begin(), groups[g].end(), [&](int a, int b) { return L.orbits[a].size() > L.orbits[b].size(); });
        for (int idx = 0; idx < (int)groups[g].size(); idx++) {
            int o = groups[g][idx];
            int size = L.orbits[o].size();
            if (size % O) die("orbit size");
            long long sig = 0;
            for (int j : L.orbits[o]) sig += j;
            q.v.push_back({o, size, size / O, g, (int)(sig % d), idx + 1 == (int)groups[g].size()});
        }
    }
    int V = q.v.size(), W = q.K + 1;
    q.cnt.assign(V + 1, {});
    q.cnt[V].assign((size_t)(2 * q.R + 1) * W, 0);
    q.cnt[V][(size_t)q.R * W] = 1;
    for (int i = V - 1; i >= 0; i--) {
        const Var &a = q.v[i];
        q.cnt[i].assign((size_t)(2 * q.R + 1) * W, 0);
        int next_target = a.last && i + 1 < V ? q.target[q.v[i + 1].grp] : 0;
        int xm = min(q.c, (int)sqrt((double)k / a.size));
        for (int r = -q.R; r <= q.R; r++)
            for (int x = -xm; x <= xm; x++) {
                int cost = a.size * x * x, rest = r - a.w * x;
                if (a.last && rest != 0) continue;
                int nr = a.last ? next_target : rest;
                if (nr < -q.R || nr > q.R) continue;
                double *out = &q.cnt[i][(size_t)(r + q.R) * W];
                const double *in = &q.cnt[i + 1][(size_t)(nr + q.R) * W];
                for (int N = cost; N < W; N++) out[N] += in[N - cost];
            }
    }
    q.total = q.at(0, q.target[q.v[0].grp], k);
    return q;
}

struct Search {
    const Problem &q;
    const Level &L;
    int k;
    vector<int> val;                 // per variable
    vector<int> dense, supp;
    set<Vec> &out;
    mutex &mu;
    long long leaves = 0;

    Search(const Problem &q, const Level &L, int k, set<Vec> &out, mutex &mu)
        : q(q), L(L), k(k), val(q.v.size()), dense(L.d), out(out), mu(mu) {}

    void leaf(int sig) {
        leaves++;
        if (sig % L.d) return;
        fill(dense.begin(), dense.end(), 0);
        supp.clear();
        for (int i = 0; i < (int)q.v.size(); i++)
            if (val[i])
                for (int j : L.orbits[q.v[i].orbit]) { dense[j] = val[i]; supp.push_back(j); }
        int d = L.d;
        for (int t : L.shifts) {
            int sum = 0;
            for (int j : supp) { int h = j + t; if (h >= d) h -= d; sum += dense[j] * dense[h]; }
            if (sum) return;
        }
        lock_guard<mutex> lock(mu);
        out.insert(dense);
    }

    // r = residual of the current group, N = residual norm
    void go(int i, int r, int N, int sig) {
        const Var &a = q.v[i];
        int xm = min(q.c, (int)sqrt((double)k / a.size));
        bool end = i + 1 == (int)q.v.size();
        for (int x = -xm; x <= xm; x++) {
            int cost = a.size * x * x, rest = r - a.w * x, NN = N - cost;
            if (NN < 0 || (a.last && rest != 0)) continue;
            int nr = a.last ? (end ? 0 : q.target[q.v[i + 1].grp]) : rest;
            if (!(q.at(i + 1, nr, NN) > 0)) continue;
            val[i] = x;
            int ns = (sig + a.sig * ((x + L.d) % L.d)) % L.d;
            if (end) leaf(ns);
            else go(i + 1, nr, NN, ns);
        }
    }
};

struct Task { int parent; vector<int> prefix; int r, N, sig; };

static void split(const Problem &q, const Level &L, int k, int parent, int depth, vector<Task> &tasks) {
    vector<Task> cur{{parent, {}, q.target[q.v[0].grp], k, 0}};
    for (int i = 0; i < depth && i + 1 < (int)q.v.size(); i++) {
        const Var &a = q.v[i];
        int xm = min(q.c, (int)sqrt((double)k / a.size));
        vector<Task> nxt;
        for (auto &t : cur)
            for (int x = -xm; x <= xm; x++) {
                int rest = t.r - a.w * x, NN = t.N - a.size * x * x;
                if (NN < 0 || (a.last && rest != 0)) continue;
                int nr = a.last ? q.target[q.v[i + 1].grp] : rest;
                if (!(q.at(i + 1, nr, NN) > 0)) continue;
                Task u = t;
                u.prefix.push_back(x);
                u.r = nr; u.N = NN;
                u.sig = (t.sig + a.sig * ((x + L.d) % L.d)) % L.d;
                nxt.push_back(u);
            }
        cur = nxt;
        if (cur.size() > 2000) break;
    }
    tasks.insert(tasks.end(), cur.begin(), cur.end());
}

static void solve_case(int n, int s) {
    auto t0 = chrono::steady_clock::now();
    int k = s * s;
    if (gcd(n, s) != 1) return;
    vector<int> M = multipliers(n, s);
    vector<int> divs;
    for (int d = 1; d <= n; d++) if (n % d == 0) divs.push_back(d);
    map<int, Level> levels;
    map<int, set<Vec>> reps;         // canonical solutions per divisor
    levels[1] = make_level(1, M);
    reps[1] = {Vec{s}};
    double leaves_total = 0;
    int dead = 0;
    bool too_big = false;
    string trail;
    // cheapest test first: can whole orbits mod n give support k and sum s at all?
    levels[n] = make_level(n, M);
    if (build(levels[n], levels[1], Vec{s}, n, k).total == 0) { dead = n; trail = " orbit-sizes"; divs.clear(); }
    for (int d : divs) {
        if (d == 1) continue;
        levels[d] = make_level(d, M);
        const Level &L = levels[d];
        // pick the parent with the fewest candidates
        int best_m = 0; double best = 0;
        vector<Problem> probs;
        for (int p : primes_of(d)) {
            int m = d / p;
            vector<Problem> ps;
            double tot = 0;
            size_t bytes = 0;
            for (const Vec &b : reps[m]) {
                Problem q = build(L, levels[m], b, n, k);
                tot += q.total;
                for (auto &c : q.cnt) bytes += c.size() * sizeof(double);
                if (bytes > (size_t)4e9) { tot = 1e300; break; }
                ps.push_back(move(q));
            }
            if (!best_m || tot < best) { best_m = m; best = tot; probs = move(ps); }
        }
        if (best > BUDGET) { too_big = true; trail += " " + to_string(d) + ":too-big(" + to_string((long long)min(best, 9e18)) + ")"; break; }
        vector<Task> tasks;
        for (int i = 0; i < (int)probs.size(); i++)
            if (probs[i].total > 0) split(probs[i], L, k, i, best > 1e5 ? 40 : 0, tasks);
        set<Vec> found;
        mutex mu;
        atomic<size_t> next{0};
        atomic<long long> leaves{0};
        auto work = [&]() {
            for (size_t i; (i = next++) < tasks.size();) {
                const Task &t = tasks[i];
                Search se(probs[t.parent], L, k, found, mu);
                for (int j = 0; j < (int)t.prefix.size(); j++) se.val[j] = t.prefix[j];
                se.go(t.prefix.size(), t.r, t.N, t.sig);
                if (se.leaves == 0) die("task reached no leaf");
                leaves += se.leaves;
            }
        };
        int T = best > 1e5 ? THREADS : 1;
        vector<thread> th;
        for (int i = 1; i < T; i++) th.emplace_back(work);
        work();
        for (auto &x : th) x.join();
        if (best > 9e15 || llround(best) != leaves) die("leaf count differs from DP count");
        leaves_total += leaves;
        for (const Vec &sol : found) reps[d].insert(canonical(L, sol));
        // every solution must fold onto a solution of every smaller level
        for (const Vec &b : reps[d])
            for (int p : primes_of(d))
                if (!reps[d / p].count(canonical(levels[d / p], fold(b, d / p)))) die("fold missing");
        trail += " " + to_string(d) + ":" + to_string(reps[d].size());
        if (reps[d].empty()) { dead = d; break; }
    }
    long long all = 0, proper = 0;
    if (!too_big && !dead) {
        const Level &L = levels[n];
        set<Vec> full;
        for (const Vec &b : reps[n])
            for (int u : L.units) full.insert(apply_unit(b, u));
        all = full.size();
        for (const Vec &b : full) {
            int i0 = -1, g = n;
            for (int i = 0; i < n; i++)
                if (b[i]) { if (i0 < 0) i0 = i; g = gcd(g, i - i0); }
            if (g == 1) proper++;
        }
    }
    double secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    printf("%d %d M=%zu %s all=%lld proper=%lld dead=%d leaves=%.0f secs=%.2f |%s", n, s, M.size(),
           too_big ? "TOOBIG" : all ? "FOUND" : "NONE", all, proper, dead, leaves_total, secs, trail.c_str());
    if (!too_big && !dead)
        for (const Vec &b : reps[n]) {
            printf(" ;");
            for (int i = 0; i < n; i++) if (b[i] > 0) printf(" +%d", i); else if (b[i] < 0) printf(" -%d", i);
        }
    printf("\n");
    fflush(stdout);
}

int main(int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--threads")) THREADS = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--budget")) BUDGET = atof(argv[++i]);
    }
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), BELOW_NORMAL_PRIORITY_CLASS);
#endif
    int n, s;
    while (scanf("%d %d", &n, &s) == 2) solve_case(n, s);
}
