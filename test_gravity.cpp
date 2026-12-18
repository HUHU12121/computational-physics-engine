#include "gravity.hpp"
#include <iostream>
using namespace gravity;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

double return_error(int n, bool rk) {
    System pair{{0.8, 0.2}};
    State y = binary(0.2), slope = pair.rhs(y);
    for (int i = 0; i < n; ++i) {
        if (rk) pair.rk4(y, 2*pi/n);
        else pair.verlet(y, slope, 2*pi/n);
    }
    return std::hypot(y[4]-y[0]-0.8, y[5]-y[1]);
}

int main() {
    System pair{{0.8, 0.2}};
    State y = binary(0.55), start = y, slope = pair.rhs(y);
    require(std::abs(pair.energy(y) + 0.08) < 1e-14, "initial energy");
    for (int i = 0; i < 500; ++i) pair.verlet(y, slope, 0.01);
    require(std::abs(pair.angular_momentum(y)-pair.angular_momentum(start)) < 1e-13, "torque");
    for (int i = 0; i < 500; ++i) pair.verlet(y, slope, -0.01);
    require(std::abs(y-start).max() < 1e-11, "time reversal");
    for (bool rk : {true, false}) {
        double p = std::log2(return_error(256, rk) / return_error(512, rk));
        std::cout << (rk ? "RK4" : "Verlet") << " order = " << p << '\n';
        require(std::abs(p - (rk ? 4 : 2)) < 0.2, "convergence");
    }
    System three{{1,2,3}};
    State f = three.rhs({0,0,0,0, 1,0,0,0, 0,2,0,0});
    for (int k : {2,3}) require(std::abs(f[k]+2*f[4+k]+3*f[8+k]) < 1e-14, "net force");
    try { pair.rhs(State(0.0,8)); }
    catch (const std::domain_error&) { return 0; }
    throw std::runtime_error("collision was ignored");
}
