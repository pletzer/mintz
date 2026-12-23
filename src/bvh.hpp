// Bounding volume hierarchy over axis aligned boxes.
#pragma once
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <vector>
#include "vec3.hpp"

namespace mintz {

struct Box {
    Vec3 lo{1e300, 1e300, 1e300};
    Vec3 hi{-1e300, -1e300, -1e300};
    void add(const Vec3& p) {
        for (int a = 0; a < 3; ++a) {
            lo[a] = std::min(lo[a], p[a]);
            hi[a] = std::max(hi[a], p[a]);
        }
    }
    void add(const Box& b) {
        add(b.lo);
        add(b.hi);
    }
    bool overlaps(const Box& b, double tol) const {
        for (int a = 0; a < 3; ++a) {
            if (lo[a] > b.hi[a] + tol || b.lo[a] > hi[a] + tol) return false;
        }
        return true;
    }
};

class Bvh {
public:
    void build(std::vector<Box> boxes) {
        boxes_ = std::move(boxes);
        order_.resize(boxes_.size());
        std::iota(order_.begin(), order_.end(), std::int64_t{0});
        nodes_.clear();
        if (!boxes_.empty()) split(0, static_cast<std::int64_t>(order_.size()));
    }

    // call f(item) for every item whose box satisfies "overlaps", which must be
    // true for a box if it is true for a box inside it
    template <class P, class F>
    void query(P&& overlaps, F&& f) const {
        if (nodes_.empty()) return;
        std::vector<std::int64_t> stack{0};
        while (!stack.empty()) {
            const std::int64_t i = stack.back();
            stack.pop_back();
            const Node& n = nodes_[i];
            if (!overlaps(n.box)) continue;
            if (n.right < 0) {
                for (std::int64_t k = n.begin; k < n.end; ++k) {
                    if (overlaps(boxes_[order_[k]])) f(order_[k]);
                }
            } else {
                stack.push_back(i + 1);
                stack.push_back(n.right);
            }
        }
    }

private:
    struct Node {
        Box box;
        std::int64_t begin, end, right;
    };

    void split(std::int64_t begin, std::int64_t end) {
        const std::size_t me = nodes_.size();
        Box box, centres;
        for (std::int64_t k = begin; k < end; ++k) {
            const Box& b = boxes_[order_[k]];
            box.add(b);
            centres.add(0.5 * (b.lo + b.hi));
        }
        nodes_.push_back({box, begin, end, -1});
        if (end - begin <= 4) return;
        int axis = 0;
        for (int a = 1; a < 3; ++a) {
            if (centres.hi[a] - centres.lo[a] > centres.hi[axis] - centres.lo[axis]) axis = a;
        }
        const std::int64_t mid = (begin + end) / 2;
        std::nth_element(order_.begin() + begin, order_.begin() + mid, order_.begin() + end,
                         [&](std::int64_t i, std::int64_t j) {
                             return boxes_[i].lo[axis] + boxes_[i].hi[axis] <
                                    boxes_[j].lo[axis] + boxes_[j].hi[axis];
                         });
        split(begin, mid);
        nodes_[me].right = static_cast<std::int64_t>(nodes_.size());
        split(mid, end);
    }

    std::vector<Box> boxes_;
    std::vector<std::int64_t> order_;
    std::vector<Node> nodes_;
};

} // namespace mintz
