# Computational physics engine

A two-body orbit can look right even when the system is losing energy. The plot below tracks the same binary for 50 periods with two fixed-step integrators.

![Last orbit and energy change for RK4 and velocity Verlet](drift.png)

RK4 loses about 0.38% of the initial energy magnitude. Most of the loss happens near closest approach, where the bodies move fastest. The Verlet error oscillates and ends at +0.11%. Its ellipse has also rotated slightly. Energy alone misses that.

The comparison uses 100 RK4 steps or 400 velocity Verlet steps per period. RK4 needs four force evaluations per step. Verlet reuses the previous acceleration, so the totals are 20,000 and 20,001. Wall time will depend on the implementation.

## Run the experiment

The solver only needs a C++17 compiler. These commands use a Unix shell.

```sh
c++ -O2 -std=c++17 orbit.cpp -o orbit
./orbit rk4 100 50 0.55 > orbit.csv
c++ -O2 -std=c++17 test_gravity.cpp -o test_gravity
./test_gravity
python -m pip install numpy matplotlib
python compare.py
```

On Windows, open the x64 Native Tools prompt and compile each source with `cl /std:c++17 /EHsc /O2 orbit.cpp` or `cl /std:c++17 /EHsc /O2 test_gravity.cpp`. Run `test_gravity.exe`, then `python compare.py`.

The four arguments are method (`rk4` or `verlet`), steps per reference period, number of periods and eccentricity. CSV columns give time in periods, relative position, total energy and angular momentum.

## Units and checks

`gravity.hpp` handles planar point masses. The example uses masses 0.8 and 0.2, with G and the relative semi-major axis both set to one. The exact period is therefore 2π. At periapsis the separation is 1 − e and the relative speed is √((1 + e)/(1 − e)). Both bodies move about their common centre of mass.

The tests halve the step at e = 0.2 and measure the position error after one period. The observed orders were 4.15 for RK4 and 2.00 for Verlet. There are also checks for net force in a three-body configuration, angular momentum, time reversal and coincident bodies.

The solver stops on exact collisions. For a very eccentric orbit, increase the step count and check convergence before trusting the result.
