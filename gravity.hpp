#pragma once

#include <cmath>
#include <stdexcept>
#include <valarray>
#include <vector>

namespace gravity {

using State = std::valarray<double>;  // x, y, vx, vy for each body
constexpr double pi = 3.14159265358979323846;

struct System {
    std::vector<double> mass;

    void check(const State& y) const {
        if (mass.empty() || y.size() != 4 * mass.size())
            throw std::invalid_argument("expected four entries per body");
        for (double m : mass)
            if (!(m > 0) || !std::isfinite(m))
                throw std::invalid_argument("mass must be positive and finite");
        for (double v : y)
            if (!std::isfinite(v)) throw std::domain_error("non-finite state");
    }

    // G = 1. Accumulate both accelerations while the separation is in hand.
    State rhs(const State& y) const {
        check(y);
        State dy(0.0, y.size());
        for (size_t i = 0; i < mass.size(); ++i) {
            const size_t a = 4 * i;
            dy[a] = y[a + 2];
            dy[a + 1] = y[a + 3];
            for (size_t j = i + 1; j < mass.size(); ++j) {
                const size_t b = 4 * j;
                double dx = y[b] - y[a], dy_pos = y[b + 1] - y[a + 1];
                double r2 = dx * dx + dy_pos * dy_pos;
                if (r2 == 0) throw std::domain_error("coincident bodies");
                double inv_r3 = 1.0 / (r2 * std::sqrt(r2));
                dy[a + 2] += mass[j] * dx * inv_r3;
                dy[a + 3] += mass[j] * dy_pos * inv_r3;
                dy[b + 2] -= mass[i] * dx * inv_r3;
                dy[b + 3] -= mass[i] * dy_pos * inv_r3;
            }
        }
        return dy;
    }

    void rk4(State& y, double h) const {
        State k1 = rhs(y);
        State k2 = rhs(y + 0.5 * h * k1);
        State k3 = rhs(y + 0.5 * h * k2);
        State k4 = rhs(y + h * k3);
        y += h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
    }

    // The end acceleration is also the start acceleration of the next step.
    void verlet(State& y, State& slope, double h) const {
        check(y);
        if (slope.size() != y.size()) throw std::invalid_argument("wrong slope size");
        for (size_t i = 0; i < y.size(); i += 4) {
            for (size_t j : {i, i + 1}) {
                y[j + 2] += 0.5 * h * slope[j + 2];
                y[j] += h * y[j + 2];
            }
        }
        slope = rhs(y);
        for (size_t i = 0; i < y.size(); i += 4) {
            y[i + 2] += 0.5 * h * slope[i + 2];
            y[i + 3] += 0.5 * h * slope[i + 3];
        }
    }

    double energy(const State& y) const {
        check(y);
        double E = 0.0;
        for (size_t i = 0; i < mass.size(); ++i) {
            size_t a = 4 * i;
            E += 0.5 * mass[i] * (y[a+2]*y[a+2] + y[a+3]*y[a+3]);
            for (size_t j = 0; j < i; ++j) {
                double r = std::hypot(y[a]-y[4*j], y[a+1]-y[4*j+1]);
                if (r == 0) throw std::domain_error("coincident bodies");
                E -= mass[i] * mass[j] / r;
            }
        }
        return E;
    }

    double angular_momentum(const State& y) const {
        check(y);
        double L = 0.0;
        for (size_t i = 0; i < mass.size(); ++i) {
            size_t a = 4 * i;
            L += mass[i] * (y[a]*y[a+3] - y[a+1]*y[a+2]);
        }
        return L;
    }
};

// Unit total mass and semi-major axis. Start at periapsis in the barycentric frame.
inline State binary(double e, double secondary = 0.2) {
    if (!(e >= 0 && e < 1 && secondary > 0 && secondary < 1))
        throw std::invalid_argument("require 0 <= e < 1 and 0 < secondary < 1");
    const double r = 1.0 - e, v = std::sqrt((1.0 + e) / r);
    const double primary = 1.0 - secondary;
    return {-secondary*r, 0, 0, -secondary*v, primary*r, 0, 0, primary*v};
}

} // namespace gravity
