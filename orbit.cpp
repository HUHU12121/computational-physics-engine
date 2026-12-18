#include "gravity.hpp"
#include <iomanip>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    using namespace gravity;
    try {
        if (argc != 5) throw std::invalid_argument("usage: orbit rk4|verlet steps_per_period periods eccentricity");
        std::string method = argv[1];
        size_t end;
        int n = std::stoi(argv[2], &end);
        if (argv[2][end] || n <= 0) throw std::invalid_argument("invalid step count");
        int periods = std::stoi(argv[3], &end);
        if (argv[3][end] || periods <= 0) throw std::invalid_argument("invalid period count");
        double e = std::stod(argv[4], &end);
        if (argv[4][end]) throw std::invalid_argument("invalid eccentricity");
        if (method != "rk4" && method != "verlet") throw std::invalid_argument("unknown method");

        System pair{{0.8, 0.2}};
        State y = binary(e);
        State slope;
        if (method == "verlet") slope = pair.rhs(y);
        const double h = 2 * pi / n;
        const long long steps = 1LL * n * periods;
        std::cout << "period,x,y,energy,Lz\n" << std::setprecision(16);
        for (long long step = 0; step <= steps; ++step) {
            std::cout << double(step)/n << ',' << y[4]-y[0] << ',' << y[5]-y[1]
                      << ',' << pair.energy(y) << ',' << pair.angular_momentum(y) << '\n';
            if (step == steps) break;
            if (method == "rk4") pair.rk4(y, h);
            else pair.verlet(y, slope, h);
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
