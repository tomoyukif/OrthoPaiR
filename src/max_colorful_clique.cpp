#include <Rcpp.h>
#include <algorithm>
#include <functional>
#include <unordered_set>
#include <vector>

using namespace Rcpp;

namespace {

inline bool colorful_vertices(const std::vector<int>& verts,
                              const std::vector<int>& color) {
    std::unordered_set<int> seen;
    for (int v : verts) {
        int c = color[static_cast<size_t>(v)];
        if (seen.count(c)) {
            return false;
        }
        seen.insert(c);
    }
    return true;
}

inline void intersect_sorted(const std::vector<int>& a,
                             const std::vector<int>& b,
                             std::vector<int>& out) {
    out.clear();
    size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i] < b[j]) {
            ++i;
        } else if (a[i] > b[j]) {
            ++j;
        } else {
            out.push_back(a[i]);
            ++i;
            ++j;
        }
    }
}

inline void subtract_neighbor(const std::vector<int>& p,
                              const std::unordered_set<int>& nbr,
                              std::vector<int>& out) {
    out.clear();
    for (int v : p) {
        if (!nbr.count(v)) {
            out.push_back(v);
        }
    }
}

inline int pivot_tomita(const std::vector<int>& px,
                        const std::vector<std::unordered_set<int>>& adj) {
    int best_u = -1;
    size_t best_cnt = 0;
    for (int u : px) {
        size_t cnt = 0;
        const auto& nu = adj[static_cast<size_t>(u)];
        for (int w : px) {
            if (nu.count(w)) {
                ++cnt;
            }
        }
        if (cnt >= best_cnt) {
            best_cnt = cnt;
            best_u = u;
        }
    }
    return best_u;
}

inline bool color_conflicts_with_R(int v,
                                   const std::vector<int>& R,
                                   const std::vector<int>& color) {
    const int cv = color[static_cast<size_t>(v)];
    for (int r : R) {
        if (color[static_cast<size_t>(r)] == cv) {
            return true;
        }
    }
    return false;
}

}  // namespace

// [[Rcpp::export]]
List cpp_em_max_cc_subg(CharacterVector vids, IntegerMatrix el, IntegerVector color) {
    const int n = vids.size();
    if (color.size() != n) {
        stop("color length must match vids length.");
    }
    if (n == 0) {
        return List::create();
    }

    std::vector<int> color_cpp(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        color_cpp[static_cast<size_t>(i)] = color[i];
    }

    std::vector<std::unordered_set<int>> adj(static_cast<size_t>(n));
    const int m = el.nrow();
    for (int i = 0; i < m; ++i) {
        int a = el(i, 0);
        int b = el(i, 1);
        if (a < 0 || b < 0 || a >= n || b >= n || a == b) {
            continue;
        }
        adj[static_cast<size_t>(a)].insert(b);
        adj[static_cast<size_t>(b)].insert(a);
    }

    std::vector<std::vector<int>> cliques;
    std::vector<int> work_inter;
    std::vector<int> work_cand;
    std::vector<int> px;

    std::function<void(std::vector<int>&, std::vector<int>&, std::vector<int>&)> bronk;
    bronk = [&](std::vector<int>& R, std::vector<int>& P, std::vector<int>& X) {
        if (P.empty() && X.empty()) {
            if (!R.empty() && colorful_vertices(R, color_cpp)) {
                cliques.push_back(R);
            }
            return;
        }
        px = P;
        px.insert(px.end(), X.begin(), X.end());
        const int u = pivot_tomita(px, adj);
        const std::unordered_set<int>* nup =
            (u >= 0) ? &adj[static_cast<size_t>(u)] : nullptr;
        subtract_neighbor(P, nup ? *nup : std::unordered_set<int>(), work_cand);
        const std::vector<int> cand_local = work_cand;
        for (int v : cand_local) {
            if (std::find(P.begin(), P.end(), v) == P.end()) {
                continue;
            }
            if (color_conflicts_with_R(v, R, color_cpp)) {
                continue;
            }
            const auto& nv = adj[static_cast<size_t>(v)];
            std::vector<int> nv_sorted(nv.begin(), nv.end());
            std::sort(nv_sorted.begin(), nv_sorted.end());
            R.push_back(v);
            intersect_sorted(P, nv_sorted, work_inter);
            std::vector<int> Pnew = work_inter;
            intersect_sorted(X, nv_sorted, work_inter);
            std::vector<int> Xnew = work_inter;
            bronk(R, Pnew, Xnew);
            R.pop_back();
            P.erase(std::remove(P.begin(), P.end(), v), P.end());
            X.push_back(v);
        }
    };

    std::vector<int> R0;
    std::vector<int> P0(n);
    for (int i = 0; i < n; ++i) {
        P0[static_cast<size_t>(i)] = i;
    }
    std::vector<int> X0;
    bronk(R0, P0, X0);

    /* Deduplicate identical cliques */
    std::sort(cliques.begin(), cliques.end());
    cliques.erase(std::unique(cliques.begin(), cliques.end()), cliques.end());

    List out(static_cast<int>(cliques.size()));
    for (size_t i = 0; i < cliques.size(); ++i) {
        const auto& verts = cliques[i];
        CharacterVector row(static_cast<int>(verts.size()));
        for (size_t j = 0; j < verts.size(); ++j) {
            row[static_cast<int>(j)] = vids[verts[j]];
        }
        out[static_cast<int>(i)] = row;
    }
    return out;
}
