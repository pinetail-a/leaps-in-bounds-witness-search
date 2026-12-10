#include <bits/stdc++.h>
using namespace std;

int main() {
    ifstream in("g_19_3.txt");
    int n, m;
    in >> n >> m;
    vector<vector<int>> adj(n);
    for (int i = 0; i < m; i++) {
        int a, b; in >> a >> b;
        adj[a].push_back(b);
        adj[b].push_back(a);
    }
    vector<int> slack(n);
    for (int i = 0; i < n; i++) slack[i] = 20 - (int)adj[i].size();

    mt19937 rng(12345);
    vector<int> c(n, 0), best_c(n, 0);
    int cur_sum = 0, best_sum = 0;

    auto can_add = [&](int x) {
        for (int nb : adj[x]) if (slack[nb] <= 0) return false;
        return true;
    };
    auto do_add = [&](int x) {
        c[x]++; cur_sum++;
        for (int nb : adj[x]) slack[nb]--;
    };
    auto do_rem = [&](int x) {
        c[x]--; cur_sum--;
        for (int nb : adj[x]) slack[nb]++;
    };

    vector<int> perm(n);
    iota(perm.begin(), perm.end(), 0);
    auto greedy_fill = [&]() {
        shuffle(perm.begin(), perm.end(), rng);
        for (int x : perm) {
            while (can_add(x)) do_add(x);
        }
    };

    greedy_fill();
    best_sum = cur_sum; best_c = c;
    cerr << "Init greedy: " << best_sum << " (n=" << n + best_sum << ")\n";

    auto t0 = chrono::steady_clock::now();
    vector<int> active;
    for (int it = 0; ; it++) {
        if ((it & 4095) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el >= 12.0) break;
        }
        // Pick a vertex x with c[x] > 0 or random x and remove conflicting ones to force x in
        int x = rng() % n;
        // Count how many active neighbors-of-neighbors block x
        vector<int> removed;
        for (int nb : adj[x]) {
            while (slack[nb] <= 0) {
                // find a vertex u in adj[nb] with c[u] > 0
                int chosen = -1, cnt = 0;
                for (int u : adj[nb]) {
                    if (c[u] > 0) {
                        cnt++;
                        if (rng() % cnt == 0) chosen = u;
                    }
                }
                if (chosen == -1) break;
                do_rem(chosen);
                removed.push_back(chosen);
            }
        }
        if (can_add(x)) do_add(x);
        // Now greedily add any freed candidates (neighbors-of-neighbors of removed)
        vector<int> added;
        if (!removed.empty()) {
            // Check random subset or all neighbors of neighbors of removed
            for (int r : removed) {
                for (int nb : adj[r]) {
                    for (int u : adj[nb]) {
                        if (can_add(u)) {
                            do_add(u);
                            added.push_back(u);
                        }
                    }
                }
            }
        }
        int delta = (int)added.size() + 1 - (int)removed.size();
        if (cur_sum > best_sum) {
            best_sum = cur_sum;
            best_c = c;
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            cerr << fixed << setprecision(2) << "[" << el << "s it=" << it << "] best_clones=" << best_sum << " (n=" << n + best_sum << ")\n";
        } else if (delta < 0 && (rng() % 100 >= 2)) {
            // Revert!
            for (int u : added) do_rem(u);
            do_rem(x);
            for (int r : removed) do_add(r);
        }
    }
    ofstream out("best_clones_19_3.txt");
    for (int i = 0; i < n; i++) if (best_c[i] > 0) out << i << " " << best_c[i] << "\n";
    cerr << "Final best_clones=" << best_sum << " (n=" << n + best_sum << ")\n";
    return 0;
}
