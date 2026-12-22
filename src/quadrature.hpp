#pragma once
#include <cmath>
#include <vector>
#include "vec3.hpp"

namespace mintz {

// barycentric offsets (u, v, w) from vertex 0 and weights on the unit k-simplex;
// the weights sum to 1/k!
struct Quadrature {
    std::vector<Vec3> x;
    std::vector<double> w;
};

inline void gaussLegendre01(int n, std::vector<double>& x, std::vector<double>& w) {
    const double pi = std::acos(-1.0);
    x.resize(n);
    w.resize(n);
    for (int i = 0; i < n; ++i) {
        double t = std::cos(pi * (i + 0.75) / (n + 0.5)), dp = 1;
        for (int it = 0; it < 100; ++it) {
            double p0 = 1, p1 = t;
            for (int k = 2; k <= n; ++k) {
                const double p2 = ((2 * k - 1) * t * p1 - (k - 1) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = n * (t * p1 - p0) / (t * t - 1);
            const double step = p1 / dp;
            t -= step;
            if (std::abs(step) < 1e-15) break;
        }
        x[i] = 0.5 * (1 + t);
        w[i] = 1.0 / ((1 - t * t) * dp * dp);
    }
}

// collapsed (Duffy) Gauss rules
inline Quadrature simplexQuadrature(int dim, int n) {
    std::vector<double> g, gw;
    gaussLegendre01(n, g, gw);
    Quadrature q;
    if (dim == 0) {
        q.x = {{0, 0, 0}};
        q.w = {1};
    } else if (dim == 1) {
        for (int i = 0; i < n; ++i) {
            q.x.push_back({g[i], 0, 0});
            q.w.push_back(gw[i]);
        }
    } else if (dim == 2) {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                q.x.push_back({g[i], (1 - g[i]) * g[j], 0});
                q.w.push_back(gw[i] * gw[j] * (1 - g[i]));
            }
    } else {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k) {
                    const double a = 1 - g[i], b = 1 - g[j];
                    q.x.push_back({g[i], a * g[j], a * b * g[k]});
                    q.w.push_back(gw[i] * gw[j] * gw[k] * a * a * b);
                }
    }
    return q;
}

} // namespace mintz
