"""Draw the figures of the theory section in the README (docs/images)."""
import matplotlib.pyplot as plt
import numpy as np
from validation_figures import AQUA, BLUE, INK, ORANGE, OUT

import ThermoElectric as te

GOLD, PINK = "#f2a600", "#ee7fac"
SAMPLES = (((0, "heating"), "no SiC", BLUE), ((1, "heating"), "1 % SiC", ORANGE), ((5, "heating"), "5 % SiC, heating", AQUA),
           ((5, "cooling"), "5 % SiC, cooling", GOLD))
CM3 = "Carrier density (cm$^{-3}$)"


def save(fig, name):
    fig.savefig(OUT / f"readme_{name}.png", dpi=130)
    plt.close(fig)


def bands():
    k, energy = te.io.read_eigenval(te.datasets.silicon_dft()["eigenval"])
    top = np.max(energy[:, 3])
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.9))
    a.plot(np.arange(len(k)), energy[:, :8] - top, color=BLUE, lw=1.5)
    edges = np.linspace(0, len(k), 5)
    a.set_xticks(edges, ["W", "L", "Γ", "X", "W"])
    a.set(ylabel="Energy from the valence-band top (eV)", xlim=(0, len(k)), title="Silicon, density-functional theory")
    files = te.datasets.silicon_dft()
    e, d = te.io.read_doscar(files["doscar"], files["volume"], gap_above=6.0)
    x = np.linspace(0, 0.8, 300)
    b.plot(x, np.interp(x, e, d) / 1e27, color=BLUE, label="density-functional theory")
    b.plot(x, te.silicon().band.dos(x) / 1e27, color=ORANGE, label="six nonparabolic valleys")
    b.set(xlabel="Energy from the conduction-band edge (eV)", ylabel="Density of states (10$^{27}$ eV$^{-1}$ m$^{-3}$)",
          title="Conduction band", ylim=(0, None))
    b.legend(fontsize=9)
    save(fig, "bands")


def fermi_level():
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.9))
    band = te.silicon().band
    for sample, label, color in SAMPLES:
        d = te.datasets.si_sic(*sample)
        t = np.linspace(d["temperature"].min(), min(d["temperature"].max(), 1200), 50)
        n = np.interp(t, d["temperature"], d["density"])
        a.plot(t, n / 1e26, color=color, label=label)
        b.plot(t, [te.fermi_level(band, x, y) for x, y in zip(n, t)], color=color)
    a.set(xlabel="Temperature (K)", ylabel="Carrier density (10$^{20}$ cm$^{-3}$)", ylim=(0, None),
          title="Measured (Hall effect)")
    b.set(xlabel="Temperature (K)", ylabel="Fermi level from the band edge (eV)", title="Calculated")
    a.legend(fontsize=9)
    save(fig, "fermi_level")


def screening():
    fig, ax = plt.subplots(figsize=(6.2, 3.9))
    m, n = te.silicon(), np.logspace(23, 27, 60)
    for t, color in ((300, BLUE), (1200, ORANGE)):
        ax.loglog(n / 1e6, [te.screening_length(m.band, m.dielectric_constant, x, t) * 1e9 for x in n], color=color,
                  label=f"{t} K")
        ax.loglog(n / 1e6, te.debye_length(m.dielectric_constant, n, t) * 1e9, color=color, ls="--", lw=1.5)
    ax.plot([], [], color="#666666", ls="--", lw=1.5, label="Debye formula")
    ax.set(xlabel=CM3, ylabel="Screening length (nm)", title="n-type silicon")
    ax.legend(fontsize=9)
    save(fig, "screening")


def lifetimes():
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.9), sharey=True)
    base = [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities()]
    extra = [te.SphericalInclusions(4e-9, 0.05, 4.05), te.GrainBoundaries(50e-9)]
    colors = {"acoustic phonons": BLUE, "intervalley phonons": ORANGE, "ionized impurities": AQUA, "alloy disorder": GOLD,
              "spherical inclusions": PINK, "grain boundaries": "#008a17"}
    names = {"spherical inclusions": "pores, 4 nm radius, 5 %", "grain boundaries": "grains, 50 nm"}
    for ax, material, more in ((axes[0], te.silicon(), []), (axes[1], te.silicon_germanium(0.2), [te.AlloyDisorder()])):
        model = te.TransportModel(material, base + more + extra)
        s = model.state(500, 1e26)
        for name, rate in model.rates(s).items():
            ax.semilogy(s.energy[1:], 1e15 / rate[1:], color=colors[name], label=names.get(name, name))
        ax.semilogy(s.energy[1:], 1e15 * model.lifetime(s)[1:], color=INK, ls="--", label="all together")
        ax.set(xlabel="Electron energy (eV)", xlim=(0, 0.6), ylim=(3, 1e4))
    axes[0].set(ylabel="Lifetime (fs)", title="Si, 500 K, 10$^{20}$ cm$^{-3}$")
    axes[1].set_title("Si$_{0.8}$Ge$_{0.2}$, 500 K, 10$^{20}$ cm$^{-3}$")
    fig.legend(*axes[1].get_legend_handles_labels(), loc="outside right center", fontsize=9)
    save(fig, "lifetimes")


def sample():
    d = te.datasets.si_sic()
    t = np.linspace(320, 1200, 23)
    n, sigma = (np.interp(t, d["temperature"], d[k]) for k in ("density", "conductivity"))

    def build(factor):
        return te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IntervalleyPhonons(),
                                                te.IonizedImpurities(empirical_factor=factor)])

    fit = te.fit_conductivity(build, 3.0, t, n, sigma)
    bulk = build(1.0).solve(t, n)
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.9))
    for ax, key, scale, label in ((axes[0], "conductivity", 1e-5, "Conductivity (10$^5$ S/m)"),
                                  (axes[1], "seebeck", 1e6, "Seebeck coefficient (µV/K)")):
        ax.plot(d["temperature"], d[key] * scale, "o", ms=5, mfc="white", mec=INK, markevery=8, label="measured")
        ax.plot(t, getattr(bulk, key) * scale, color=BLUE, label="nothing fitted")
        ax.plot(t, getattr(fit.prediction, key) * scale, color=ORANGE, label="one parameter fitted to the conductivity")
        ax.set(xlabel="Temperature (K)", ylabel=label)
    axes[0].set_ylim(0, 5)
    axes[0].legend(fontsize=9)
    save(fig, "sample")


def pores():
    n = np.logspace(25, 27, 17)
    bulk = te.bulk_silicon_model()
    phi, medium = 0.05, te.effective_medium
    cases = (("spheres, 3 nm radius", te.SphericalInclusions(3e-9, phi, 4.05), medium.spheres, BLUE, "-"),
             ("cylinders, 2 nm radius", te.CylindricalInclusions(2e-9, phi, 4.05), medium.cylinders_across, ORANGE, "-"),
             ("any convex shape, volume/surface 1 nm", te.ConvexPores(1e-9, phi), medium.spheres, AQUA, "--"))
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
    for column, t in zip(axes.T, (500, 1000)):
        r = bulk.solve(t, n)
        column[0].axhline(1, color=INK, label="no pores")
        column[1].semilogx(n / 1e6, r.power_factor * 1e3, color=INK)
        for label, pore, factor, color, style in cases:
            porous = bulk.with_(pore).solve(t, n).scaled(factor(phi))
            column[0].semilogx(n / 1e6, porous.seebeck / r.seebeck, color=color, ls=style, label=label)
            column[1].semilogx(n / 1e6, porous.power_factor * 1e3, color=color, ls=style)
        best = [te.best_threshold(bulk, t, x)[1] * 1e3 for x in n]
        column[1].semilogx(n / 1e6, best, color="#777777", ls=":", label="bound with ideal filtering, no pores")
        column[0].set(title=f"{t} K", ylim=(0.95, 1.05))
        column[1].set(xlabel=CM3, ylim=(0, None))
    axes[0, 0].set_ylabel("Seebeck coefficient / without pores")
    axes[1, 0].set_ylabel("Power factor (mW m$^{-1}$ K$^{-2}$)")
    axes[0, 0].legend(fontsize=9)
    axes[1, 0].legend(fontsize=9)
    fig.suptitle("Silicon with 5 % pores")
    save(fig, "pores")


def filtering():
    model, u = te.bulk_silicon_model(), np.linspace(0, 0.5, 400)
    n = np.logspace(25, 27, 41)
    pf = np.array([te.ideal_filtering(model, 300, x, u)["power_factor"] for x in n]).T * 1e3
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    image = ax.pcolormesh(n / 1e6, u, pf, cmap="Blues", shading="gouraud", vmin=0, rasterized=True)
    ax.plot(n / 1e6, u[np.argmax(pf, axis=0)], color=ORANGE, label="best threshold")
    ax.plot(n / 1e6, [te.fermi_level(model.material.band, x, 300) for x in n], color=INK, ls="--", lw=1.5, label="Fermi level")
    ax.set(xscale="log", xlabel=CM3, ylabel="Threshold energy (eV)", ylim=(0, 0.5), title="Ideal filtering in silicon, 300 K")
    ax.grid(False)
    ax.legend(fontsize=9, loc="upper left")
    fig.colorbar(image, label="Power factor (mW m$^{-1}$ K$^{-2}$)")
    save(fig, "filtering")
    print("300 K, power factor without / with ideal filtering at 1e19, 1e20, 1e21:", pf[0, ::20].round(2),
          pf.max(axis=0)[::20].round(2), "thresholds", u[np.argmax(pf, axis=0)][::20].round(3))


def lorenz():
    fig, ax = plt.subplots(figsize=(6.2, 3.9))
    n = np.logspace(24, 27, 31)
    for t, color in ((300, BLUE), (1000, ORANGE)):
        r = te.bulk_silicon_model().solve(t, n)
        ax.semilogx(n / 1e6, r.lorenz * 1e8, color=color, label=f"{t} K")
        print(t, "K: Lorenz number at 1e18..1e21", (r.lorenz[::10] * 1e8).round(2),
              "kappa_e", r.thermal_conductivity[::10].round(2))
    for value, name, x, shift in ((1.485, "light doping, acoustic phonons", 3e18, -12), (2.443, "metal", 1.1e18, 3)):
        ax.axhline(value, color="#777777", lw=1, ls=":")
        ax.annotate(name, (x, value), xytext=(0, shift), textcoords="offset points", fontsize=9, color="#555555")
    ax.set(xlabel=CM3, ylabel="Lorenz number (10$^{-8}$ V$^2$ K$^{-2}$)", ylim=(1.1, 2.7), title="n-type silicon")
    ax.legend(fontsize=9, loc="lower right")
    save(fig, "lorenz")


if __name__ == "__main__":
    for draw in (bands, fermi_level, screening, lifetimes, sample, pores, filtering, lorenz):
        draw()
