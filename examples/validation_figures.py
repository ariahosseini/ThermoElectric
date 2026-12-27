"""Draw the validation figures shown in the documentation (docs/images)."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import ThermoElectric as te

OUT = Path(__file__).resolve().parents[1] / "docs" / "images"
BLUE, ORANGE, AQUA, INK = "#257de0", "#f47230", "#00b894", "#333333"
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6",
                     "axes.axisbelow": True, "lines.linewidth": 2, "legend.frameon": False, "font.size": 10.5,
                     "figure.constrained_layout.use": True})


def silicon():
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.9))
    n = np.logspace(20, 27, 29)
    a.semilogx(n / 1e6, te.bulk_silicon_model().solve(300, n).mobility * 1e4, color=BLUE, label="model, nothing fitted")
    a.semilogx(n / 1e6, te.datasets.silicon_mobility_fit(n) * 1e4, color=INK, ls="--", label="measured (Masetti et al. 1983)")
    a.set(xlabel="Carrier density (cm$^{-3}$)", ylabel="Mobility (cm$^2$ V$^{-1}$ s$^{-1}$)", ylim=(0, None),
          title="n-type Si at 300 K")
    a.legend(fontsize=9)
    d = te.datasets.si_sic(0)
    t = np.linspace(320, 1200, 45)
    r = te.bulk_silicon_model().solve(t, np.interp(t, d["temperature"], d["density"]))
    b.plot(t, r.seebeck * 1e6, color=BLUE, label="model, nothing fitted")
    b.plot(d["temperature"], d["seebeck"] * 1e6, "o", ms=5, mfc="white", mec=INK, markevery=8,
           label="measured (arXiv:2110.13375)")
    b.set(xlabel="Temperature (K)", ylabel="Seebeck coefficient (µV/K)", title="P-doped Si, 3 to 5×10$^{20}$ cm$^{-3}$")
    b.legend(fontsize=9)
    fig.savefig(OUT / "validation_silicon.png", dpi=130)


def silicon_germanium():
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.9))
    model = te.TransportModel(te.silicon_germanium(0.3), [te.AcousticPhonons(), te.IntervalleyPhonons(),
                                                         te.IonizedImpurities(), te.AlloyDisorder()])
    t = np.linspace(300, 860, 15)
    for (n, d), color in zip(sorted(te.datasets.sige_vining().items()), (BLUE, ORANGE, AQUA)):
        r = model.solve(t, n)
        mantissa = n / 10 ** np.floor(np.log10(n))
        a.plot(t, r.conductivity / 1e5, color=color, label=f"{mantissa:.3g}×10$^{{{int(np.log10(n)) - 6}}}$ cm$^{{-3}}$")
        b.plot(t, r.seebeck * 1e6, color=color)
        for ax, key, scale in ((a, "conductivity", 1e-5), (b, "seebeck", 1e6)):
            ax.plot(d[key][0], d[key][1] * scale, "o", ms=6, mfc="white", mec=color)
    a.set(xlabel="Temperature (K)", ylabel="Conductivity (10$^5$ S/m)", ylim=(0, None), title="One fitted parameter")
    b.set(xlabel="Temperature (K)", ylabel="Seebeck coefficient (µV/K)", title="Predicted")
    a.legend(fontsize=9, title="lines: model, circles: Vining 1991", title_fontsize=9)
    fig.suptitle("n-type Si$_{0.7}$Ge$_{0.3}$")
    fig.savefig(OUT / "validation_sige.png", dpi=130)


def inclusions():
    from ThermoElectric.scattering.inclusions import _wells, sphere_cross_section
    fig, ax = plt.subplots(figsize=(6.6, 4.1))
    band, energy, r = te.silicon().band, 0.1, 4e-9
    k, m = float(band.wavevector(energy)), float(band.scattering_mass(energy))
    size = np.logspace(-2, 0, 600)
    hard = sphere_cross_section(k, None, r)
    s = te.carrier_state(te.silicon(), 300, 1e26)
    speed = float(band.scattering_velocity(energy)) * 3 * 0.05 / (4 * np.pi * r ** 3)
    weak = np.interp(energy, s.energy, te.BornInclusions("sphere", (r,), 0.05, 1e-3, valley="sphere").rate(s)) / speed / hard
    ax.semilogx(size, [sphere_cross_section(k, _wells(k, m, u), r) / hard for u in size], color=BLUE, label="barrier, exact")
    ax.semilogx(size, [sphere_cross_section(k, _wells(k, m, -u), r) / hard for u in size], color=ORANGE, label="well, exact")
    ax.semilogx(size, weak * (size / 1e-3) ** 2, color=INK, ls="--", lw=1.5, label="Born approximation, both")
    ax.axhline(1, color="#777777", lw=1, ls=":", label="hard wall")
    ax.set(xlabel="Height of the barrier or depth of the well (eV)", ylabel="Scattering rate / hard-wall rate", ylim=(0, 3),
           title="Electron at 0.1 eV, spheres of 4 nm radius")
    ax.legend(fontsize=9, loc="upper left")
    fig.savefig(OUT / "validation_inclusions.png", dpi=130)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    silicon(), silicon_germanium(), inclusions()
    print("wrote", *sorted(p.name for p in OUT.glob("validation_*.png")))
