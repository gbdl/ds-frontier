"""Plot two slices of the fixed-flux potential with the same energy allowance."""

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_minimum as model
from check_finite_well import WELL_PPM


def main(out=HERE):
    out.mkdir(parents=True, exist_ok=True)
    reference = np.r_[np.zeros(7), 1.6234e-7, 9.95035e-6, -0.000604075, 0.0]
    # Only the orientation of the metric slice uses the auxiliary flux choice.
    axis_windings = model.images(1900 / 0.998)
    metric_hessian = model.hessian(reference, axis_windings, n1=0.0, geff=79968)[
        :10, :10
    ]
    soft = np.linalg.eigh(metric_hessian)[1][:, 0]
    soft *= np.sign(soft[0])
    fine = model.images(3800.0)
    reference_weight = model.casimir(reference, fine)[0]
    reference_energy = model.tree(reference).sum() - reference_weight
    trial_upper = 1e6 * reference_energy + WELL_PPM * reference_weight

    c = np.unique(np.r_[np.linspace(-0.13, 0.18, 103), 0.0])
    metric_energies, metric_weights = [], []
    for displacement in c:
        fields = reference.copy()
        fields[:10] += displacement * soft
        weyl = np.exp(-sum(fields[:7]))
        casimir = model.casimir(fields, fine)[0]
        metric_energies.append(weyl * (model.tree(fields).sum() - casimir))
        metric_weights.append(weyl * casimir)

    b = np.linspace(-0.35, 0.35, 101)
    wall_energies = []
    for amplitude in b:
        fields = reference.copy()
        fields[-1] = amplitude
        wall_energies.append(model.tree(fields).sum() - reference_weight)

    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "dejavuserif",
            "font.size": 8,
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(6.45, 2.95))
    fig.subplots_adjust(left=0.105, right=0.985, bottom=0.19, top=0.79, wspace=0.13)
    slices = [
        (c, metric_energies, metric_weights),
        (b, wall_energies, reference_weight),
    ]
    print("Trial in log lengths, shears and wall amplitude", reference)
    print("Metric axis", soft)
    print("Winding cutoff 3800. The plotted energy unit is 1e-6 D_star.")
    for panel, ax, (coordinate, energies, weights) in zip("ab", axes, slices):
        energy = 1e6 * np.asarray(energies)
        epsilon = WELL_PPM * np.asarray(weights)
        lower = energy - epsilon
        np.savetxt(
            out / f"figure4{panel}.csv",
            np.c_[
                coordinate,
                energy,
                lower,
                energy + epsilon,
                np.full_like(energy, trial_upper),
                np.broadcast_to(weights, energy.shape),
            ],
            header=("c" if panel == "a" else "b")
            + ",energy,lower,upper,upper_at_trial,local_Casimir_over_Dstar",
            delimiter=",",
            comments="",
        )
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=".9", linewidth=0.5)
        band = ax.fill_between(coordinate, lower, energy + epsilon, color="#cfdfeb")
        (curve,) = ax.plot(coordinate, energy, color="#164f65", lw=1.5)
        trial = ax.axhline(trial_upper, color="#a74b29", ls="--", lw=1.0)
        ax.scatter([0], [trial_upper], marker="D", s=16, color="#a74b29", zorder=4)
        ax.scatter(coordinate[[0, -1]], lower[[0, -1]], color="#164f65", s=21, zorder=4)
        assert min(lower) > 0 and min(lower[[0, -1]]) > trial_upper
        print("Lowest endpoint energies and upper trial:", lower[[0, -1]], trial_upper)
    axes[0].set(
        ylim=(0, 4000),
        xticks=[-0.13, 0, 0.1, 0.18],
        xlabel=r"Metric displacement $c$",
        ylabel=r"Energy  $10^6\,\mathcal{V}/D_\star$",
    )
    axes[1].set(xticks=[-0.35, 0, 0.35], xlabel=r"Wilson-line amplitude $b$")
    axes[0].set_title(r"(a) Vary the metric, $b=0$", fontsize=9)
    axes[1].set_title(r"(b) Vary $b$, metric fixed", fontsize=9)
    fig.legend(
        [curve, band, trial],
        [
            r"Homogeneous energy $\mathcal{V}_0$",
            r"Allowed band $\mathcal{V}_0\pm\epsilon$",
            "Upper energy at the central trial",
        ],
        loc="upper center",
        ncol=3,
        frameon=False,
        fontsize=7.5,
        columnspacing=1.6,
    )
    wall_gap = (
        1e6 * wall_energies[-1] - WELL_PPM * reference_weight - trial_upper
    ) / reference_weight
    print("Remaining right-endpoint gap in ppm of the local Casimir:", wall_gap)
    assert round(wall_gap) == 195
    fig.savefig(out / "energy-well.pdf")
    plt.close(fig)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    main(parser.parse_args().output)
