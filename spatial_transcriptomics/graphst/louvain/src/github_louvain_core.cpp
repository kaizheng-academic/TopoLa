#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <utility>
#include <vector>

// Standalone ARM build of the algorithm in the GitHub files
// jl_clust.cpp, jl_mnew.cpp, cluster_jl_cpp.m and louvain.m.

namespace {

struct LevelResult {
    std::vector<int> com;  // 1-based, reindexed by descending community size.
    double modularity = 0.0;
    int niter = 0;
};

std::pair<std::vector<int>, std::vector<int>> reindex_com(
    const std::vector<int>& old_com) {
    std::vector<int> labels = old_com;
    std::sort(labels.begin(), labels.end());
    labels.erase(std::unique(labels.begin(), labels.end()), labels.end());

    std::vector<std::pair<int, int>> size_label;
    size_label.reserve(labels.size());
    for (int label : labels) {
        int size = 0;
        for (int value : old_com) {
            if (value == label) ++size;
        }
        size_label.emplace_back(size, label);
    }
    std::stable_sort(
        size_label.begin(), size_label.end(),
        [](const auto& a, const auto& b) { return a.first > b.first; });

    std::vector<int> out(old_com.size(), 0);
    std::vector<int> sizes;
    sizes.reserve(size_label.size());
    for (std::size_t i = 0; i < size_label.size(); ++i) {
        sizes.push_back(size_label[i].first);
        for (std::size_t j = 0; j < old_com.size(); ++j) {
            if (old_com[j] == size_label[i].second) out[j] = static_cast<int>(i) + 1;
        }
    }
    return {out, sizes};
}

double compute_modularity(const std::vector<int>& com,
                          const std::vector<double>& mat, int n) {
    const double total = std::accumulate(mat.begin(), mat.end(), 0.0);
    if (total == 0.0) return 0.0;
    int max_com = *std::max_element(com.begin(), com.end());
    double mod = 0.0;
    for (int label = 1; label <= max_com; ++label) {
        double ec = 0.0;
        double et = 0.0;
        for (int i = 0; i < n; ++i) {
            if (com[i] != label) continue;
            const double* row = mat.data() + static_cast<std::size_t>(i) * n;
            for (int j = 0; j < n; ++j) {
                et += row[j];
                if (com[j] == label) ec += row[j];
            }
        }
        mod += ec / total - (et / total) * (et / total);
    }
    return mod;
}

std::pair<std::vector<int>, int> find_comty(const std::vector<double>& in, int n) {
    std::vector<double> delta_q(n, 0.0), k(n, 0.0), sum_in(n, 0.0),
        sum_tot(n, 0.0), self(n, 0.0);
    std::vector<int> com(n), csize(n, 1);
    std::iota(com.begin(), com.end(), 0);

    double m2 = 0.0;
    for (int i = 0; i < n; ++i) {
        double mt = 0.0;
        for (int j = 0; j < n; ++j) {
            double value = in[static_cast<std::size_t>(i) * n + j];
            m2 += value;
            mt += value;
            if (i == j) self[i] = value;
        }
        k[i] = mt;
        sum_tot[i] = mt;
        sum_in[i] = self[i];
    }

    bool gain = true;
    int niter = 0;
    double new_mod = 0.0;
    for (int i = 0; i < n; ++i) {
        new_mod += sum_in[i] / m2 - (sum_tot[i] / m2) * (sum_tot[i] / m2);
    }

    while (gain && niter < 100) {
        double cur_mod = new_mod;
        gain = false;
        for (int i = 0; i < n; ++i) {
            int ci = com[i];
            double best_increase = 0.0;
            int best_com = ci;
            std::fill(delta_q.begin(), delta_q.end(), 0.0);

            com[i] = -1;
            for (int node = 0; node < n; ++node) {
                if (com[node] == ci) {
                    sum_in[ci] -= 2.0 * in[static_cast<std::size_t>(i) * n + node];
                }
            }
            sum_in[ci] -= self[i];
            sum_tot[ci] -= k[i];
            csize[ci]--;

            for (int j = 0; j < n; ++j) {
                int cj = com[j];
                double edge = in[static_cast<std::size_t>(i) * n + j];
                if (edge != 0.0 && cj != -1 && delta_q[cj] == 0.0) {
                    double ki_in = 0.0;
                    for (int node = 0; node < n; ++node) {
                        if (com[node] == cj) {
                            ki_in += 2.0 * in[static_cast<std::size_t>(i) * n + node];
                        }
                    }
                    delta_q[cj] = ki_in / m2 -
                                  (2.0 * k[i] * sum_tot[cj]) / (m2 * m2);
                    if (delta_q[cj] > best_increase) {
                        best_increase = delta_q[cj];
                        best_com = cj;
                    }
                }
            }

            if (best_increase > 0.0) {
                if (best_com != ci) gain = true;
            } else {
                best_com = ci;
            }

            for (int node = 0; node < n; ++node) {
                if (com[node] == best_com) {
                    sum_in[best_com] +=
                        2.0 * in[static_cast<std::size_t>(i) * n + node];
                }
            }
            sum_in[best_com] += self[i];
            sum_tot[best_com] += k[i];
            com[i] = best_com;
            csize[best_com]++;
        }

        new_mod = 0.0;
        for (int label = 0; label < n; ++label) {
            if (sum_tot[label] > 0.0) {
                new_mod += sum_in[label] / m2 -
                           (sum_tot[label] / m2) * (sum_tot[label] / m2);
            }
        }
        if (new_mod - cur_mod <= 0.0) gain = false;
        niter++;
    }

    for (int& value : com) value += 1;
    return {com, niter};
}

LevelResult one_level(const std::vector<double>& input, int n) {
    std::vector<double> mat(static_cast<std::size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            mat[static_cast<std::size_t>(i) * n + j] =
                input[static_cast<std::size_t>(i) * n + j] +
                input[static_cast<std::size_t>(j) * n + i];
        }
    }
    auto raw = find_comty(mat, n);
    auto reindexed = reindex_com(raw.first);
    return {reindexed.first, compute_modularity(reindexed.first, mat, n), raw.second};
}

std::vector<double> aggregate_matrix(const std::vector<double>& original,
                                     int n, const std::vector<int>& full_com,
                                     int ncom) {
    std::vector<double> out(static_cast<std::size_t>(ncom) * ncom, 0.0);
    for (int i = 0; i < n; ++i) {
        int ci = full_com[i] - 1;
        for (int j = 0; j < n; ++j) {
            int cj = full_com[j] - 1;
            out[static_cast<std::size_t>(ci) * ncom + cj] +=
                original[static_cast<std::size_t>(i) * n + j];
        }
    }
    return out;
}

LevelResult recursive_louvain(const double* adj, int n) {
    std::vector<double> original(static_cast<std::size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            original[static_cast<std::size_t>(i) * n + j] =
                adj[static_cast<std::size_t>(i) * n + j] +
                adj[static_cast<std::size_t>(j) * n + i];
        }
    }

    auto first_raw = find_comty(original, n);
    auto first_reindexed = reindex_com(first_raw.first);
    LevelResult first{first_reindexed.first,
                      compute_modularity(first_reindexed.first, original, n),
                      first_raw.second};
    std::vector<LevelResult> levels{first};
    std::vector<int> full = first.com;

    while (true) {
        int ncom = *std::max_element(full.begin(), full.end());
        std::vector<double> reduced = aggregate_matrix(original, n, full, ncom);
        LevelResult reduced_level = one_level(reduced, ncom);

        std::vector<int> mapped(n, 0);
        for (int i = 0; i < n; ++i) mapped[i] = reduced_level.com[full[i] - 1];
        auto mapped_reindexed = reindex_com(mapped);
        std::vector<int> next_full = std::move(mapped_reindexed.first);

        if (next_full == full) break;
        LevelResult next{next_full,
                         compute_modularity(next_full, original, n),
                         reduced_level.niter};
        levels.push_back(next);
        full = std::move(next_full);
    }

    return *std::max_element(
        levels.begin(), levels.end(),
        [](const LevelResult& a, const LevelResult& b) {
            return a.modularity < b.modularity;
        });
}

}  // namespace

extern "C" int github_louvain(const double* adjacency, int n, int* communities,
                              double* modularity, int* iterations) {
    if (!adjacency || !communities || n <= 0) return 1;
    LevelResult result = recursive_louvain(adjacency, n);
    for (int i = 0; i < n; ++i) communities[i] = result.com[i];
    if (modularity) *modularity = result.modularity;
    if (iterations) *iterations = result.niter;
    return 0;
}
