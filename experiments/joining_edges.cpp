// Weighted-growth union-find decoding with a choice of spanning forest. Built and called by
// experiments/joining_edges.py, which also checks it against the decoders in this repository.
//
// Growth, ties and clusters follow docs/reference-decoder.md. The forest is one of:
//   search    breadth-first over all fully grown edges, from the lowest node (the default rule)
//   joining   only the edges that joined two clusters. The edges that a growth step completes are
//             taken in increasing ID, and each one whose ends are still in different clusters joins
// The joining edges form exactly one tree per cluster, so they determine the correction.

#include <algorithm>
#include <cstdint>
#include <functional>
#include <queue>
#include <tuple>
#include <vector>

// Decodes `shots` rows. Returns 0, or 1 if a syndrome has no correction.
extern "C" int decode_batch(int nodes, int edge_count, const int64_t* ends, bool joining,
                            int64_t shots, const uint8_t* syndromes, uint8_t* corrections) {
    std::vector<std::vector<int>> incident(nodes), border(nodes);
    for (int e = 0; e < edge_count; e++) {
        incident[ends[2 * e]].push_back(e);
        incident[ends[2 * e + 1]].push_back(e);
    }
    std::vector<int> parent(nodes), size(nodes), lowest(nodes), last_step(nodes), tree_edge(nodes);
    std::vector<int> completed, order;
    std::vector<uint8_t> odd(nodes), defect(nodes), seen(nodes);
    std::vector<uint8_t> support(edge_count), in_forest(edge_count);
    auto find = [&](int x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    };
    auto other_end = [&](int e, int x) { return int(ends[2 * e] ^ ends[2 * e + 1] ^ x); };

    for (int64_t shot = 0; shot < shots; shot++) {
        const uint8_t* syndrome = syndromes + shot * nodes;
        uint8_t* correction = corrections + shot * edge_count;
        std::fill(support.begin(), support.end(), 0);
        std::fill(in_forest.begin(), in_forest.end(), 0);
        std::fill(seen.begin(), seen.end(), 0);
        std::fill(correction, correction + edge_count, 0);

        using Entry = std::tuple<size_t, int, int>;  // Boundary nodes, last step, lowest node.
        std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
        for (int x = 0; x < nodes; x++) {
            parent[x] = lowest[x] = x;
            size[x] = 1;
            last_step[x] = 0;
            odd[x] = defect[x] = syndrome[x];
            border[x].assign(1, x);
            if (odd[x]) queue.push({1, 0, x});
        }
        for (int step = 1; !queue.empty();) {
            auto [_, grown_at, node] = queue.top();
            queue.pop();
            int root = find(node);
            if (last_step[root] != grown_at) continue;  // Absorbed or grown since it was queued.
            if (border[root].empty()) return 1;
            completed.clear();
            for (int x : border[root])
                for (int e : incident[x])
                    if (support[e] < 2 && ++support[e] == 2) completed.push_back(e);
            std::sort(completed.begin(), completed.end());
            for (int e : completed) {
                int a = find(ends[2 * e]), b = find(ends[2 * e + 1]);
                if (a == b) continue;
                in_forest[e] = 1;
                if (size[a] < size[b]) std::swap(a, b);
                parent[b] = a;
                size[a] += size[b];
                odd[a] ^= odd[b];
                lowest[a] = std::min(lowest[a], lowest[b]);
                border[a].insert(border[a].end(), border[b].begin(), border[b].end());
            }
            root = find(node);
            std::erase_if(border[root], [&](int x) {
                return std::all_of(incident[x].begin(), incident[x].end(),
                                   [&](int e) { return support[e] == 2; });
            });
            last_step[root] = step++;
            if (odd[root]) queue.push({border[root].size(), last_step[root], lowest[root]});
        }

        const std::vector<uint8_t>& usable = joining ? in_forest : support;
        const uint8_t wanted = joining ? 1 : 2;
        for (int x = 0; x < nodes; x++) {
            if (!syndrome[x]) continue;
            int start = lowest[find(x)];
            if (seen[start]) continue;
            order.assign(1, start);
            seen[start] = 1;
            for (size_t k = 0; k < order.size(); k++)
                for (int e : incident[order[k]]) {
                    int next = other_end(e, order[k]);
                    if (usable[e] != wanted || seen[next]) continue;
                    seen[next] = 1;
                    tree_edge[next] = e;
                    order.push_back(next);
                }
            for (size_t k = order.size() - 1; k > 0; k--) {
                int leaf = order[k];
                if (!defect[leaf]) continue;
                correction[tree_edge[leaf]] = 1;
                defect[other_end(tree_edge[leaf], leaf)] ^= 1;
            }
        }
    }
    return 0;
}
