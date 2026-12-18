"""Compare trajectories for roughly the same number of gravity evaluations."""
import io
import os
from pathlib import Path
import subprocess

import matplotlib.pyplot as plt
import numpy as np


def run(method, n):
    exe = Path(__file__).with_name("orbit.exe" if os.name == "nt" else "orbit")
    csv = subprocess.check_output([str(exe.resolve()), method, str(n), "50", "0.55"])
    return np.genfromtxt(io.BytesIO(csv), delimiter=",", names=True)


if __name__ == "__main__":
    fig, (path, drift) = plt.subplots(1, 2, figsize=(10, 3.8), width_ratios=[1, 1.55],
                                      layout="constrained")
    for method, n, colour in [("rk4", 100, "#b54428"), ("verlet", 400, "#006b73")]:
        data = run(method, n)
        energy = data["energy"]
        error = (energy - energy[0]) / abs(energy[0])
        label = f"{method.upper() if method == 'rk4' else 'Verlet'} · {n} steps/orbit"
        path.plot(data["x"][-n-1:], data["y"][-n-1:], color=colour, lw=1.7)
        drift.plot(data["period"], 100*error, color=colour, lw=0.8, label=label)
        print(method, "final dE/|E0| = %.5g, max |dL| = %.3g" %
              (error[-1], np.max(np.abs(data["Lz"] - data["Lz"][0]))))
    theta = np.linspace(0, 2*np.pi, 400)
    path.plot(np.cos(theta)-0.55, np.sqrt(1-0.55**2)*np.sin(theta), "k--", lw=1)
    path.scatter(0, 0, color="black", s=18)
    path.set(aspect="equal", xlabel="Relative x", ylabel="Relative y", title="Last orbit and exact ellipse")
    drift.set(xlabel="Time in orbital periods", ylabel="Energy change / |initial energy| (%)",
              title="Energy drift at a fixed force budget")
    drift.legend(frameon=False)
    for ax in (path, drift):
        ax.spines[["right", "top"]].set_visible(False)
    fig.savefig("drift.png", dpi=165)
