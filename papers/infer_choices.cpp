// Which choices left open by arXiv:1709.06218 reproduce its Fig. 6?
//
// A union-find decoder written from the paper alone, sharing no code with QUTRIC's decoders. It
// exists to test readings of the paper, not to be fast or reused. papers/infer_choices.py runs it.
//
//   infer_choices L time growth boundary ties p shots seed
//     time      none (2D) | periodic (L layers on a 3-torus) | open (L noisy layers, 1 perfect)
//     growth    uniform (Algorithm 2) | weighted (Section 5, one cluster at a time)
//               | rounds (Algorithm 2, but only the clusters tied for the smallest boundary grow)
//               Append -duplicates to uniform or rounds to skip the deduplication in step (iv). A
//               cluster is then listed once for each listed cluster that fused into it, and grows
//               that many times in a round, before any fusion.
//     boundary  vertices | edges      what "boundary size" counts, for weighted and rounds
//     ties      oldest | newest | random   which of several smallest clusters grows, for weighted
//
// Prints: shots, shots where either spatial logical flips, flips of logical 1 and of logical 2.

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <queue>
#include <string>
#include <tuple>
#include <vector>

struct SplitMix64 {
    uint64_t state;
    uint64_t next() {
        uint64_t z = state += 0x9E3779B97F4A7C15ull;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        return z ^ (z >> 31);
    }
    double uniform() { return (next() >> 11) * 0x1.0p-53; }
};

struct Edge {
    int u, v;
    int crosses;  // Bit 0 or 1 if the edge crosses the seam that logical 1 or 2 is read from.
};

int main(int argc, char** argv) {
    if (argc != 9) {
        fprintf(stderr, "usage: infer_choices L time growth boundary ties p shots seed\n");
        return 2;
    }
    const int L = atoi(argv[1]);
    const std::string time = argv[2], boundary = argv[4], ties = argv[5];
    std::string growth = argv[3];
    const size_t suffix = growth.find("-duplicates");
    const bool duplicates = suffix != std::string::npos;
    if (duplicates) growth.resize(suffix);
    if ((growth != "uniform" && growth != "rounds" && growth != "weighted") ||
        (duplicates && growth == "weighted")) {
        fprintf(stderr, "unknown growth %s\n", argv[3]);
        return 2;
    }
    const double p = atof(argv[6]);
    const long shots = atol(argv[7]);
    SplitMix64 rng{strtoull(argv[8], nullptr, 10)};

    const int layers = time == "none" ? 1 : time == "open" ? L + 1 : L;
    const int time_steps = time == "none" ? 0 : L;  // Each noisy round has one time edge per node.
    const int nodes = layers * L * L;
    auto node = [&](int t, int r, int c) { return ((t % layers) * L + r % L) * L + c % L; };

    std::vector<Edge> edges;
    for (int t = 0; t < layers; t++)
        for (int r = 0; r < L; r++)
            for (int c = 0; c < L; c++) {
                edges.push_back({node(t, r, c), node(t, r, c + 1), c == L - 1 ? 1 : 0});
                edges.push_back({node(t, r, c), node(t, r + 1, c), r == L - 1 ? 2 : 0});
                if (t < time_steps) edges.push_back({node(t, r, c), node(t + 1, r, c), 0});
            }
    std::vector<std::vector<int>> incident(nodes);
    for (int e = 0; e < (int)edges.size(); e++) {
        incident[edges[e].u].push_back(e);
        incident[edges[e].v].push_back(e);
    }

    std::vector<int> parent(nodes), size(nodes), odd(nodes), version(nodes), defect(nodes);
    std::vector<int> measured(nodes);  // Boundary size of each listed cluster.
    std::vector<int> support(edges.size()), tree_edge(nodes), completed, active, order;
    std::vector<char> seen(nodes);
    std::vector<std::vector<int>> border(nodes);

    auto find = [&](int x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    };
    auto merge = [&](const Edge& e) {
        int a = find(e.u), b = find(e.v);
        if (a == b) return;
        if (size[a] < size[b]) std::swap(a, b);
        parent[b] = a;
        size[a] += size[b];
        odd[a] ^= odd[b];
        border[a].insert(border[a].end(), border[b].begin(), border[b].end());
        border[b].clear();
    };
    auto grow = [&](int root) {
        for (int x : border[root])
            for (int e : incident[x])
                if (support[e] < 2 && ++support[e] == 2) completed.push_back(e);
    };
    auto prune = [&](int root) {
        size_t kept = 0;
        for (int x : border[root]) {
            bool open = false;
            for (int e : incident[x]) open |= support[e] < 2;
            if (open) border[root][kept++] = x;
        }
        border[root].resize(kept);
    };
    auto boundary_size = [&](int root) {
        if (boundary == "vertices") return (int)border[root].size();
        int count = 0;
        for (int x : border[root])
            for (int e : incident[x]) count += support[e] < 2;
        return count;
    };
    uint64_t clock = 0;
    auto tie_key = [&]() -> uint64_t {
        if (ties == "random") return rng.next();
        return ties == "newest" ? ~++clock : ++clock;
    };

    long failures = 0, flips_1 = 0, flips_2 = 0;
    for (long shot = 0; shot < shots; shot++) {
        for (int x = 0; x < nodes; x++) {
            parent[x] = x;
            size[x] = 1;
            defect[x] = version[x] = seen[x] = 0;
            border[x].assign(1, x);
        }
        int residual = 0;  // Seam crossings of error XOR correction.
        for (size_t e = 0; e < edges.size(); e++) {
            support[e] = 0;
            if (rng.uniform() < p) {
                defect[edges[e].u] ^= 1;
                defect[edges[e].v] ^= 1;
                residual ^= edges[e].crosses;
            }
        }
        active.clear();
        for (int x = 0; x < nodes; x++)
            if ((odd[x] = defect[x])) active.push_back(x);

        if (growth != "weighted") {
            for (int root : active) measured[root] = boundary_size(root);
            while (!active.empty()) {
                std::vector<int> chosen = active;
                if (growth == "rounds") {
                    int smallest = INT_MAX;
                    for (int root : active) smallest = std::min(smallest, measured[root]);
                    std::erase_if(chosen, [&](int root) { return measured[root] != smallest; });
                }
                completed.clear();
                for (int root : chosen) grow(root);
                for (int e : completed) merge(edges[e]);
                // Only a completed edge changes a cluster's boundary.
                for (int e : completed) measured[find(edges[e].u)] = -1;
                std::vector<int> next;
                for (int old : active) {
                    int root = find(old);
                    if (!odd[root] || (seen[root] && !duplicates)) continue;
                    if (measured[root] < 0) {
                        prune(root);
                        measured[root] = boundary_size(root);
                    }
                    seen[root] = 1;
                    next.push_back(root);
                }
                for (int root : next) seen[root] = 0;
                active = next;
            }
        } else {
            using Entry = std::tuple<int, uint64_t, int, int>;  // size, tie, root, version
            std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
            for (int root : active) queue.push({boundary_size(root), tie_key(), root, 0});
            while (!queue.empty()) {
                auto [_, tie, root, seen_version] = queue.top();
                queue.pop();
                if (parent[root] != root || !odd[root] || version[root] != seen_version) continue;
                completed.clear();
                grow(root);
                for (int e : completed) merge(edges[e]);
                int grown = find(root);
                prune(grown);
                version[grown]++;
                if (odd[grown])
                    queue.push({boundary_size(grown), tie_key(), grown, version[grown]});
            }
        }

        // Peel a breadth-first tree of the grown edges from the leaves inwards.
        for (int start = 0; start < nodes; start++) {
            if (!defect[start] || seen[start]) continue;
            order.assign(1, start);
            seen[start] = 1;
            for (size_t k = 0; k < order.size(); k++)
                for (int e : incident[order[k]]) {
                    int other = edges[e].u ^ edges[e].v ^ order[k];
                    if (support[e] == 2 && !seen[other]) {
                        seen[other] = 1;
                        tree_edge[other] = e;
                        order.push_back(other);
                    }
                }
            for (size_t k = order.size() - 1; k > 0; k--) {
                int x = order[k];
                if (!defect[x]) continue;
                const Edge& e = edges[tree_edge[x]];
                defect[x] = 0;
                defect[e.u ^ e.v ^ x] ^= 1;
                residual ^= e.crosses;
            }
            if (defect[start]) {
                fprintf(stderr, "bug: peeling left a defect\n");
                return 1;
            }
        }
        failures += residual != 0;
        flips_1 += residual & 1;
        flips_2 += residual >> 1;
    }
    printf("%ld,%ld,%ld,%ld\n", shots, failures, flips_1, flips_2);
}
