import sys
import numpy as np
import matplotlib.pyplot as plt


def main():
    if len(sys.argv) != 2:
        print(f"Usage: python {sys.argv[0]} output.txt")
        return 1

    filename = sys.argv[1]

    # Assumes comma-separated data with no header:
    # rho, u, p
    data = np.loadtxt(filename, delimiter=",")

    if data.ndim != 2 or data.shape[1] != 3:
        raise ValueError("Expected three columns: rho, u, p")

    rho = data[:, 0]
    velocity = data[:, 1]
    pressure = data[:, 2]

    # If the file does not contain x, use the sample index.
    x = np.arange(len(rho))

    fig, axes = plt.subplots(3, 1, figsize=(8, 8), sharex=True)

    axes[0].plot(x, rho, linewidth=1.5)
    axes[0].set_ylabel(r"$\rho$")
    axes[0].grid(True)

    axes[1].plot(x, velocity, linewidth=1.5)
    axes[1].set_ylabel(r"$u$")
    axes[1].grid(True)

    axes[2].plot(x, pressure, linewidth=1.5)
    axes[2].set_ylabel(r"$p$")
    axes[2].set_xlabel("Sample index")
    axes[2].grid(True)

    fig.suptitle("Exact Euler Riemann Solution")
    fig.tight_layout()

    plt.show()

    # Optional:
    # fig.savefig("solution.png", dpi=300)


if __name__ == "__main__":
    raise SystemExit(main())