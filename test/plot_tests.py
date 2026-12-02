import glob
import os
import numpy as np
import matplotlib.pyplot as plt # type: ignore
import matplotlib.cm as cm      # type: ignore

DATA_DIR = "data"
PI_TICKS = [-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi]
PI_LABELS = [r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"]


def _flip_norm(tflip):
    pos = tflip[tflip > 0]
    if pos.size > 0 and pos.min() < pos.max():
        return "log"
    return None


def plot_simple_pendulum_map(filename, out, title):
    if not os.path.exists(filename):
        return
    data = np.loadtxt(filename)
    n = int(np.sqrt(len(data)))
    if n * n != len(data):
        print(f"Skipping incomplete file: {filename}")
        return

    theta = data[:, 0].reshape(n, n)
    p = data[:, 1].reshape(n, n)
    tflip = data[:, 2].reshape(n, n)

    fig, ax = plt.subplots(figsize=(6.5, 5))

    tflip_masked = np.ma.masked_where(tflip == 0.0, tflip)
    cmap_flip = cm.inferno.copy()
    cmap_flip.set_bad(color="black")

    mesh = ax.pcolormesh(
        theta, p, tflip_masked, cmap=cmap_flip, shading="nearest", norm=_flip_norm(tflip)
    )
    fig.colorbar(mesh, ax=ax, label="Flip time")

    ax.set_xlim(-np.pi, np.pi)
    ax.set_ylim(-np.pi, np.pi)
    ax.set_xticks(PI_TICKS, PI_LABELS)
    ax.set_yticks(PI_TICKS, PI_LABELS)
    ax.set_xlabel(r"$\theta_0$")
    ax.set_ylabel(r"$p_0$")
    ax.set_title(title)

    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Saved {out}")


def plot_trajectory(filename, out):
    if not os.path.exists(filename):
        return
    data = np.loadtxt(filename)
    t, th1, th2 = data[:, 0], data[:, 1], data[:, 2]

    x1, y1 = np.sin(th1), -np.cos(th1)
    x2, y2 = x1 + np.sin(th2), y1 - np.cos(th2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

    ax1.plot(t, th1, label=r"$\theta_1$", lw=1.2)
    ax1.plot(t, th2, label=r"$\theta_2$", lw=1.2, alpha=0.85)
    ax1.set_xlabel("Time")
    ax1.set_ylabel("Angle (rad)")
    ax1.set_title("Double Pendulum Angles")
    ax1.legend()
    ax1.grid(alpha=0.3)

    ax2.plot(x2, y2, lw=0.8, color="crimson", alpha=0.8)
    ax2.set_aspect("equal")
    ax2.set_xlim(-2.2, 2.2)
    ax2.set_ylim(-2.2, 2.2)
    ax2.set_xlabel(r"$x_2$")
    ax2.set_ylabel(r"$y_2$")
    ax2.set_title("Tip Trajectory")
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Saved {out}")


def plot_phase_map(filename, out, xlabel, ylabel, title_prefix):
    if not os.path.exists(filename):
        return
    data = np.loadtxt(filename)
    n = int(np.sqrt(len(data)))
    if n * n != len(data):
        print(f"Skipping incomplete file: {filename}")
        return

    x = data[:, 0].reshape(n, n)
    y = data[:, 1].reshape(n, n)
    tflip = data[:, 2].reshape(n, n)
    lya = data[:, 3].reshape(n, n)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    tflip_masked = np.ma.masked_where(tflip == 0.0, tflip)
    cmap_flip = cm.inferno.copy()
    cmap_flip.set_bad(color="black")

    m1 = ax1.pcolormesh(
        x, y, tflip_masked, cmap=cmap_flip, shading="nearest", norm=_flip_norm(tflip)
    )
    fig.colorbar(m1, ax=ax1, label="Flip time")
    ax1.set_title(f"{title_prefix}: Flip Time")

    m2 = ax2.pcolormesh(x, y, lya, cmap="viridis", shading="nearest")
    fig.colorbar(m2, ax=ax2, label="MLE")
    ax2.set_title(f"{title_prefix}: Lyapunov Exponent")

    for ax in (ax1, ax2):
        ax.set_xlim(-np.pi, np.pi)
        ax.set_ylim(-np.pi, np.pi)
        ax.set_xticks(PI_TICKS, PI_LABELS)
        ax.set_yticks(PI_TICKS, PI_LABELS)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)

    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Saved {out}")


def plot_poincare(pattern, out):
    files = sorted(glob.glob(pattern))
    if not files:
        return

    ncols = 2
    nrows = int(np.ceil(len(files) / ncols))
    fig, axs = plt.subplots(nrows, ncols, figsize=(11, 4.5 * nrows), squeeze=False)
    cmap = plt.get_cmap("tab20")

    for idx, fname in enumerate(files):
        ax = axs[idx // ncols, idx % ncols]
        with open(fname, "r") as f:
            energy = float(f.readline().split(":")[1].strip())

        data = np.loadtxt(fname)
        if data.size == 0:
            continue
        if data.ndim == 1:
            data = data.reshape(1, -1)

        trajs, q2, p2 = data[:, 0].astype(int), data[:, 1], data[:, 2]
        for t in np.unique(trajs):
            mask = trajs == t
            ax.scatter(q2[mask], p2[mask], s=1.5, alpha=0.75, color=cmap(t % 20))

        p2_lim = np.sqrt(2.0 * (energy + 3.0)) * 1.1
        ax.set_xlim(-np.pi, np.pi)
        ax.set_ylim(-p2_lim, p2_lim)
        ax.set_xticks(PI_TICKS, PI_LABELS)
        ax.set_xlabel(r"$\theta_2$")
        ax.set_ylabel(r"$p_2$")
        ax.set_title(rf"Poincaré Section ($E = {energy:.2f}$)")
        ax.grid(alpha=0.3, linestyle=":")

    for idx in range(len(files), nrows * ncols):
        axs[idx // ncols, idx % ncols].axis("off")

    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    plot_simple_pendulum_map(
        os.path.join(DATA_DIR, "pendulum_flip_map.dat"),
        os.path.join(DATA_DIR, "pendulum_flip_map.png"),
        "Simple Pendulum Flip Map (Forest-Ruth 4)",
    )
    plot_simple_pendulum_map(
        os.path.join(DATA_DIR, "pendulum_flip_map_tao.dat"),
        os.path.join(DATA_DIR, "pendulum_flip_map_tao.png"),
        "Simple Pendulum Flip Map (Tao 4)",
    )
    plot_trajectory(
        os.path.join(DATA_DIR, "test_dp_trajectory.dat"),
        os.path.join(DATA_DIR, "test_dp_trajectory.png"),
    )
    plot_phase_map(
        os.path.join(DATA_DIR, "test_dp_position_map.dat"),
        os.path.join(DATA_DIR, "test_dp_position_map.png"),
        r"$\theta_1$",
        r"$\theta_2$",
        "Position Space",
    )
    plot_phase_map(
        os.path.join(DATA_DIR, "test_dp_momentum_map.dat"),
        os.path.join(DATA_DIR, "test_dp_momentum_map.png"),
        r"$p_1$",
        r"$p_2$",
        "Momentum Space",
    )
    plot_poincare(
        os.path.join(DATA_DIR, "test_dp_poincare_E*.dat"),
        os.path.join(DATA_DIR, "test_dp_poincare.png"),
    )