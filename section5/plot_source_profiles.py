"""Figure 2. Plot the long mode and the isolated pole in the reference geometry."""

from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_minimum as model

OUT = Path(__file__).resolve().parent

INK, PALE, ACCENT = "#164f65", "#d9e6eb", "#a74b29"
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["DejaVu Serif"],
        "mathtext.fontset": "dejavuserif",
        "font.size": 8.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "legend.frameon": False,
        "legend.fontsize": 6.9,
        "pdf.fonttype": 42,
    }
)


def make_axes():
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 2.65), layout="constrained")
    for ax in axes:
        ax.grid(axis="y", color="0.90", linewidth=0.5)
        ax.set_axisbelow(True)
    return fig, axes


def source_profiles(out=OUT):
    out.mkdir(parents=True, exist_ok=True)
    X, Y, U, V, F, W, Z = model.L_REF
    twist = 4 * F / (X * Y)
    magnetic = 8 * model.Q / (U * V * F * Z)
    x = np.linspace(0.0, 1.0, 1201)
    xi = (x + 0.25) % 0.5 - 0.25
    h_x = twist * magnetic * X**2 * (1.0 / 96.0 - xi**2 / 2)
    fig, (left, right) = make_axes()
    left.plot(x, 100 * h_x, color=INK, lw=1.7)
    for centre in (0.25, 0.75):
        left.axvline(centre, color="0.5", ls=":", lw=0.8)
    left.axhline(0, color="0.45", lw=0.65)
    left.set(
        xlim=(0, 1),
        xlabel=r"Long coordinate $x$ (covering period)",
        ylabel=r"Projected warp $100\,h_x$",
        xticks=[0, 0.25, 0.5, 0.75, 1],
    )
    left.set_title("(a) The compact source array", loc="left", fontsize=9)
    radius = np.linspace(7, 40, 400)
    right.plot(radius, 100 * (-np.pi / radius**3), color=INK, lw=1.7)
    right.scatter(
        [7, 16], -100 * np.pi / np.array([7.0, 16.0]) ** 3, color=ACCENT, s=12, zorder=3
    )
    right.set(
        xlim=(6, 40),
        xlabel=r"Proper distance $r/\ell_{11}$",
        ylabel=r"Single-source warp $100\,(K_{\rm self}-1)$",
        xticks=[7, 16, 25, 40],
    )
    right.set_title("(b) The exterior of one five-plane", loc="left", fontsize=9)
    assert abs((h_x[1:] + h_x[:-1]).mean() / 2) < 1e-7
    print("Reference X, Y, U, V, F, W, Z in ell_11", model.L_REF)
    print("Panel a, min and max of 100 h_x", 100 * h_x.min(), 100 * h_x.max())
    marks = np.array([7.0, 16.0])
    pole = lambda r: -100 * np.pi / r**3
    print("Panel b, 100 (K_self - 1) at r/ell_11 = 7 and 16", pole(marks))
    np.savetxt(
        out / "figure2a.csv",
        np.c_[x, 100 * h_x],
        delimiter=",",
        header="x,100_h_x",
        comments="",
    )
    np.savetxt(
        out / "figure2b.csv",
        np.c_[radius, pole(radius)],
        delimiter=",",
        header="r_over_ell11,100_Kminus1",
        comments="",
    )
    np.savetxt(
        out / "figure2b-points.csv",
        np.c_[marks, pole(marks)],
        delimiter=",",
        header="r_over_ell11,100_Kminus1",
        comments="",
    )
    fig.savefig(out / "source-profiles.pdf")
    plt.close(fig)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    source_profiles(parser.parse_args().output)
