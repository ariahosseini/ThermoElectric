"""Draw the figures of the theory section in the README (docs/images)."""
import warnings
from concurrent.futures import ProcessPoolExecutor

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from validation_figures import AQUA, BLUE, INK, ORANGE, OUT

import ThermoElectric as te
from ThermoElectric.scattering.ellipsoid import scaled_axes

GOLD, PINK = "#f2a600", "#ee7fac"
SAMPLES = (((0, "heating"), "no SiC", BLUE), ((1, "heating"), "1 % SiC", ORANGE), ((5, "heating"), "5 % SiC, heating", AQUA),
           ((5, "cooling"), "5 % SiC, cooling", GOLD))
CM3 = "Carrier density (cm$^{-3}$)"
SIC = {"radius": 4e-9, "inclusion": te.silicon_carbide(), "offset": -0.45}         # 8 nm particles of undoped 3C-SiC
SAMPLE = {"temperature": 500, "density": 2.8e26}
OFFSETS = ((-0.45, "SiC 0.45 eV below Si", BLUE), (0.0, "no step", ORANGE), (0.2, "SiC 0.2 eV above Si", AQUA))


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
    a.set(xlabel="Temperature (K)", ylabel="Carrier density (10$^{20}$ cm$^{-3}$)",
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
    """Lifetimes on logarithmic axes, and the share of each mechanism in the total rate."""
    model = te.TransportModel(te.silicon_germanium(0.2), [
        te.IonizedImpurities(), te.AlloyDisorder(), te.IntervalleyPhonons(), te.AcousticPhonons(), te.GrainBoundaries(50e-9),
        te.SphericalInclusions(4e-9, 0.05, 4.05)])
    s = model.state(500, 1e26)
    keep = s.energy > 0.004
    e, rates = s.energy[keep], {k: v[keep] for k, v in model.rates(s).items()}
    total = sum(rates.values())
    names = {"spherical inclusions": "pores, 4 nm radius, 5 %", "grain boundaries": "grains, 50 nm"}
    colors = [AQUA, GOLD, ORANGE, BLUE, "#008a17", PINK]

    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.1))
    for (name, rate), color in zip(rates.items(), colors):
        a.loglog(e, 1e15 / rate, color=color, label=names.get(name, name))
    a.loglog(e, 1e15 / total, color=INK, ls="--", label="all together")
    a.set(xlabel="Electron energy (eV)", ylabel="Lifetime (fs)", xlim=(0.005, 1), ylim=(3, 1500), title="Lifetimes")
    b.stackplot(e, [100 * r / total for r in rates.values()], colors=colors, edgecolor="white", linewidth=1)
    b.set(xlabel="Electron energy (eV)", ylabel="Share of all scattering (%)", xlim=(0.004, 0.6), ylim=(0, 100),
          title="Which mechanism scatters most?")
    fig.suptitle("Si$_{0.8}$Ge$_{0.2}$ at 500 K, 10$^{20}$ cm$^{-3}$")
    fig.legend(*a.get_legend_handles_labels(), loc="outside right center", fontsize=9)
    save(fig, "lifetimes")
    for x in (0.02, 0.1, 0.3):
        print(f"{x} eV:", {k: round(float(np.interp(x, e, 100 * r / total))) for k, r in rates.items()})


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
    axes[0].set(yscale="log", ylim=(0.5, 8))
    axes[0].set_yticks([0.5, 1, 2, 4, 8], ["0.5", "1", "2", "4", "8"])
    axes[0].minorticks_off()
    axes[0].legend(fontsize=9)
    save(fig, "sample")


def pores():
    """Power factor of porous silicon against doping, and against the pore radius."""
    bulk, medium, barrier, t = te.bulk_silicon_model(), te.effective_medium, 4.05, 500
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    n = np.logspace(25, 27, 25)
    a.semilogx(n / 1e6, bulk.solve(t, n).power_factor * 1e3, color=INK, label="no pores")
    for label, pore, factor, color in (
            ("spheres, 3 nm radius", te.SphericalInclusions(3e-9, 0.05, barrier), medium.spheres, BLUE),
            ("cylinders, 2 nm radius", te.CylindricalInclusions(2e-9, 0.05, barrier), medium.cylinders_across, ORANGE)):
        r = bulk.with_(pore).solve(t, n).scaled(factor(0.05))
        a.semilogx(n / 1e6, r.power_factor * 1e3, color=color, label=label)
    a.semilogx(n / 1e6, [te.best_threshold(bulk, t, x)[1] * 1e3 for x in n], color="#777777", ls=":",
               label="bound with ideal filtering")
    a.set(xlabel=CM3, ylabel="Power factor (mW m$^{-1}$ K$^{-2}$)", ylim=(0, None), title="5 % pores")
    a.legend(fontsize=9)

    radius, density = np.geomspace(1, 30, 25), 1e26
    reference = float(bulk.solve(t, density).power_factor)
    for phi, color in ((0.02, "#8fc1f5"), (0.05, BLUE), (0.10, "#0b4a94")):
        pf = [float(bulk.with_(te.SphericalInclusions(r * 1e-9, phi, barrier)).solve(t, density).power_factor) for r in radius]
        lost = medium.spheres(phi)
        b.semilogx(radius, 100 * (np.array(pf) / reference * lost - 1), color=color, label=f"{phi:.0%} porosity")
        b.axhline(100 * (lost - 1), color=color, ls="--", lw=1.2)
        print(phi, "power factor change at 1, 3, 10 nm", np.round(np.interp([1, 3, 10], radius, pf) / reference * lost - 1, 3))
    b.plot([], [], color="#777777", ls="--", lw=1.2, label="lost volume alone")
    b.set_xticks([1, 3, 10, 30], ["1", "3", "10", "30"])
    b.set(xlabel="Pore radius (nm)", ylabel="Change of the power factor (%)", title="Spherical pores, 10$^{20}$ cm$^{-3}$")
    b.legend(fontsize=9, loc="lower right")
    fig.suptitle("Porous silicon at 500 K")
    save(fig, "pores")


def aligned_bands():
    """Band edge in and around a SiC particle, and the height of the barrier for particles of any size."""
    si, sic, nm = te.silicon(), SIC["inclusion"], 1e9
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.8, 4.2))
    for offset, label, color in OFFSETS[:2]:
        z = te.align_sphere(SIC["radius"], offset, si, sic, **SAMPLE)
        r = np.concatenate([z.r[z.inside], [z.radius, z.radius], z.r[~z.inside]]) * nm
        e = np.concatenate([z.band_edge[z.inside], [z.rim + offset, z.rim], z.band_edge[~z.inside]])
        a.plot(np.append(-r[::-1], r), np.append(e[::-1], e), color=color, label=f"{label} at the contact")
        print(f"offset {offset} eV: Fermi level {z.fermi_level:.3f}, center {z.center:.3f}, rim {z.rim:.3f} eV, "
              f"{z.carriers_inside:.0f} electrons inside")
    a.axhline(z.fermi_level, color=INK, ls=":", lw=1.4)
    a.text(-7.8, z.fermi_level + 0.012, "Fermi level", fontsize=9)
    a.axvspan(-z.radius * nm, z.radius * nm, color="#777777", alpha=0.1, lw=0)
    a.text(0, -0.27, "SiC", ha="center")
    a.set(xlabel="Distance from the center (nm)", ylabel="Conduction-band edge (eV)", xlim=(-8, 8), ylim=(-0.3, 0.42),
          title="8 nm particle, 2.8×10$^{20}$ cm$^{-3}$")
    a.legend(fontsize=9, loc="upper center")
    radius = np.geomspace(1.5e-9, 50e-9, 30)
    for n, label, color in ((1e26, "1×10$^{20}$ cm$^{-3}$", "#8fc1f5"), (2.8e26, "2.8×10$^{20}$ cm$^{-3}$", BLUE),
                            (1e27, "1×10$^{21}$ cm$^{-3}$", "#0b4a94")):
        center = [te.align_sphere(x, SIC["offset"], si, sic, SAMPLE["temperature"], n).center for x in radius]
        b.semilogx(2 * radius * nm, center, color=color, label=label)
        level = te.fermi_level(si.band, n, SAMPLE["temperature"])
        b.axhline(level, color=color, ls=":", lw=1.4)
        print(f"{n:.1e}: center at 4, 8, 20, 40, 100 nm width", np.interp([2, 4, 10, 20, 50], radius * nm, center).round(3),
              "Fermi level", round(level, 3))
    b.plot([], [], color="#777777", ls=":", lw=1.4, label="Fermi level")
    b.axhline(0, color=INK, lw=0.8)
    b.set_xticks([4, 10, 20, 40, 100], ["4", "10", "20", "40", "100"])
    b.minorticks_off()
    b.set(xlabel="Width of the particle (nm)", ylabel="SiC band edge at the center (eV)", title="Height of the barrier")
    b.legend(fontsize=9)
    fig.suptitle("Undoped SiC in n-type silicon at 500 K, measured from the band edge of silicon")
    save(fig, "aligned_bands")


def sic_filtering():
    """Silicon with 5 % SiC: measured, and the two limits of the calculated barrier."""
    si, path = te.silicon(), 2.5e-9                       # the path is fitted to the sample without SiC, see docs/validation.md
    matrix = te.bulk_silicon_model().with_(te.GrainBoundaries(path))
    d, volume = te.datasets.si_sic(5), te.effective_medium.spheres(0.05)
    t = np.linspace(330, 1190, 19)
    n = np.interp(t, d["temperature"], d["density"])
    plain = matrix.solve(t, n).scaled(volume)
    apart = matrix.with_(te.AlignedInclusions(volume_fraction=0.05, **SIC)).solve(t, n).scaled(volume)
    barrier = np.array([te.align_sphere(SIC["radius"], SIC["offset"], si, SIC["inclusion"], x, y).center for x, y in zip(t, n)])
    crossed = [te.ideal_filtering(matrix, x, y, np.array([u])) for x, y, u in zip(t, n, barrier)]
    sigma, seebeck = (np.array([float(x[k][0]) for x in crossed]) for k in ("conductivity", "seebeck"))
    sigma = sigma * volume
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.2))
    for ax, key, scale, filtered, label in ((axes[0], "conductivity", 1e-5, sigma, "Conductivity (10$^5$ S/m)"),
                                            (axes[1], "seebeck", 1e6, seebeck, "Seebeck coefficient (µV/K)")):
        ax.plot(d["temperature"], d[key] * scale, "o", ms=5, mfc="white", mec=INK, markevery=8, label="measured, 5 % SiC")
        ax.plot(t, getattr(plain, key) * scale, color="#777777", ls="--", label="model without a barrier")
        ax.plot(t, getattr(apart, key) * scale, color=BLUE, label="separate particles")
        ax.plot(t, filtered * scale, color=ORANGE, label="every electron has to cross the barrier")
        ax.set(xlabel="Temperature (K)", ylabel=label)
        measured = np.interp(t, d["temperature"], d[key])
        for name, y in (("without", getattr(plain, key)), ("separate", getattr(apart, key)), ("crossed", filtered)):
            print(f"{key}, {name}: rms {np.sqrt(np.mean((y / measured - 1) ** 2)):.3f}, "
                  f"ratio {(y / measured).min():.2f} to {(y / measured).max():.2f}")
    axes[0].set_ylim(0, None)
    axes[0].legend(fontsize=9, loc="lower left")
    fig.suptitle(f"Silicon with 5 % SiC: calculated barrier {barrier.min():.2f} to {barrier.max():.2f} eV, not fitted")
    save(fig, "sic_filtering")


def ellipsoid(energy=0.1):
    """Scattering between states on an ellipsoidal valley of silicon."""
    band, radius = te.silicon().band, SIC["radius"]
    k = float(band.wavevector(energy)) / 1e9
    along, across = scaled_axes(band)
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13.5, 4.2), width_ratios=(1.25, 1, 1.35))
    angle = np.linspace(0, 2 * np.pi, 300)
    a.plot(k * along * np.cos(angle), k * across * np.sin(angle), color=BLUE, lw=2)
    a.plot(k * np.cos(angle), k * np.sin(angle), color="#777777", ls="--", lw=1.2)
    start, end = (np.array([k * along * np.cos(x), k * across * np.sin(x)]) for x in (0.45, 1.9))
    for tail, tip, color, label, place in (((0, 0), start, INK, "$\\mathbf{k}$", (0.62, -0.02)),
                                           ((0, 0), end, INK, "$\\mathbf{k}'$", (-0.42, 0.22)),
                                           (end, start, ORANGE, "$\\mathbf{q}$", (0.45, 0.52))):
        a.annotate("", tip, tail, arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.8, "shrinkA": 0, "shrinkB": 0})
        a.text(*place, label, color=color, fontsize=13)
    a.set(xlabel="Along the valley (nm$^{-1}$)", ylabel="Across the valley (nm$^{-1}$)", aspect="equal", ylim=(-1.25, 1.25),
          title=f"Energy surface at {energy:g} eV")
    nm = radius * 1e9
    b.fill(nm * along * np.cos(angle), nm * across * np.sin(angle), color=BLUE, alpha=0.25, lw=0)
    b.plot(nm * along * np.cos(angle), nm * across * np.sin(angle), color=BLUE, lw=2)
    b.plot(nm * np.cos(angle), nm * np.sin(angle), color="#777777", ls="--", lw=1.2)
    b.set(xlabel="Along the valley (nm)", ylabel="Across the valley (nm)", aspect="equal", ylim=(-6.2, 6.2),
          title="Inclusion after scaling")
    s = te.carrier_state(te.silicon(), **SAMPLE)
    particles = te.AlignedInclusions(volume_fraction=0.05, **SIC)
    lines = [(y, *style) for y, style in zip(particles.axis_rates(s), (("along the valley", AQUA, "-"),
                                                                      ("across the valley", ORANGE, "-")))]
    lines += [(particles.rate(s), "average", BLUE, "-"),
              (te.AlignedInclusions(volume_fraction=0.05, valley="sphere", **SIC).rate(s), "spherical valley", "#777777", "--")]
    for y, label, color, style in lines:
        c.plot(s.energy, y / 1e12, color=color, ls=style, label=label)
    c.set(xlabel="Energy from the band edge (eV)", ylabel="Rate (10$^{12}$ s$^{-1}$)", xlim=(0, 0.5), ylim=(0, 3.4),
          title="5 % SiC, 8 nm particles, aligned bands")
    c.legend(fontsize=9, ncols=2, loc="upper center")
    save(fig, "ellipsoid")
    shares = [np.interp([0.05, 0.1, 0.3], s.energy, y) for y, *_ in lines]
    print("across/along", np.round(shares[1] / shares[0], 2), "average/sphere", np.round(shares[2] / shares[3], 2))


def valley():
    """Lifetime of electrons that meet flat barriers and aligned SiC, and the energy where it is shortest."""
    s = te.carrier_state(te.silicon(), 1200, 1e26)
    energy = np.linspace(0.004, 0.6, 1500)

    def lifetime(radius, barrier):
        return 1e15 / np.interp(energy, s.energy, te.SphericalInclusions(radius, 0.05, barrier).rate(s))

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13.8, 4.2))
    for u, color, style in ((0.05, "#0b4a94", "-"), (0.1, BLUE, "-"), (0.2, "#8fc1f5", "-"), (1.1, "#777777", "--")):
        tau = lifetime(4e-9, u)
        a.semilogy(energy, tau, color=color, ls=style, label=f"{u:g} eV")
        i = np.argmin(tau)
        if i < len(tau) - 1:
            a.plot(energy[i], tau[i], "o", ms=7, color=color)
        print(f"barrier {u} eV: shortest at {energy[i]:.3f} eV, {tau[i]:.0f} fs; at 0.5 eV {np.interp(0.5, energy, tau):.0f} fs")
    a.legend(title="barrier", fontsize=9, title_fontsize=9, loc="upper left", ncols=2)
    doped = te.carrier_state(te.silicon(), **SAMPLE)
    for offset, label, color in OFFSETS:
        particles = te.AlignedInclusions(volume_fraction=0.05, **{**SIC, "offset": offset})
        tau = 1e15 / np.interp(energy, doped.energy, particles.rate(doped))
        b.semilogy(energy, tau, color=color, label=label)
        i = 60 + np.argmin(tau[60:])
        b.plot(energy[i], tau[i], "o", ms=7, color=color)
        z = particles.bands(doped)
        print(f"aligned, offset {offset} eV: center {z.center:.3f}, rim {z.rim:.3f}, "
              f"shortest at {energy[i]:.3f} eV, {tau[i]:.0f} fs, "
              f"longest below 0.2 eV {tau[energy < 0.2][30:].max():.0f} fs, at 0.5 eV {np.interp(0.5, energy, tau):.0f} fs")
    b.legend(title="at the contact", fontsize=9, title_fontsize=9, loc="upper left")
    for ax, title in ((a, "Flat barrier, 4 nm radius"), (b, "SiC with aligned bands, 4 nm radius")):
        ax.set(xlabel="Energy from the band edge (eV)", ylabel="Lifetime (fs)", xlim=(0, 0.5), ylim=(90, 3e4), title=title)
        ax.set_yticks([100, 1000, 10000], ["100", "1000", "10000"])
    barriers = np.linspace(0.02, 0.4, 20)
    c.plot([0, 0.4], [0, 0.4], color="#777777", ls=":", label="energy = barrier")
    for radius, color in ((2e-9, ORANGE), (4e-9, BLUE), (8e-9, AQUA)):
        low = [energy[np.argmin(lifetime(radius, u))] for u in barriers]
        c.plot(barriers, low, color=color, label=f"{radius * 1e9:g} nm radius")
        print(radius, np.round(low, 3))
    c.set(xlabel="Flat barrier (eV)", ylabel="Energy of the shortest lifetime (eV)", xlim=(0, 0.4), ylim=(0, 0.6),
          title="Position of the valley")
    c.legend(fontsize=9)
    fig.suptitle("Silicon with 5 % spheres: scattering by the inclusions alone")
    save(fig, "valley")


def _solve(model, t, n):
    return model.solve(t, n)


def inclusion_map(t=600, n=3e26, fraction=0.05):
    """Change of the Seebeck coefficient and the power factor for any radius and band offset, with aligned bands."""
    model = te.bulk_silicon_model()
    reference = model.solve(t, n)
    radius, offset = np.geomspace(1, 8, 13), np.linspace(-0.6, 0.6, 17)
    models = [model.with_(te.AlignedInclusions(r * 1e-9, fraction, SIC["inclusion"], u)) for u in offset for r in radius]
    with ProcessPoolExecutor() as pool:
        results = list(pool.map(_solve, models, [t] * len(models), [n] * len(models), chunksize=2))
    change = np.array([[x.seebeck / reference.seebeck - 1, x.power_factor / reference.power_factor - 1] for x in results])
    change = 100 * change.T.reshape(2, len(offset), len(radius))
    colors = LinearSegmentedColormap.from_list("change", ["#a32020", "#e8736f", "#efefef", "#6ba8ec", "#174f96"])
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
    for ax, z, title, limit in zip(axes, change, ("Seebeck coefficient", "Power factor"), (8, 24)):
        image = ax.pcolormesh(radius, offset, z, cmap=colors, vmin=-limit, vmax=limit, shading="gouraud", rasterized=True)
        lines = ax.contour(radius, offset, z, levels=[-20, -10, -5, -2, 2, 5], colors=INK, linewidths=0.8, linestyles="-")
        ax.clabel(lines, fmt="%+g %%", fontsize=8)
        ax.axhline(0, color=INK, lw=1, ls=":")
        ax.set(xscale="log", xlabel="Radius (nm)", title=title)
        ax.set_xticks([1, 2, 4, 8], ["1", "2", "4", "8"])
        ax.minorticks_off()
        ax.grid(False)
        fig.colorbar(image, ax=ax, label="Change (%)")
    axes[0].set_ylabel("Step at the contact, inclusion − silicon (eV)")
    fig.suptitle(f"{fraction:.0%} spheres of undoped SiC, {t} K, 3×10$^{{20}}$ cm$^{{-3}}$: effect of scattering")
    save(fig, "inclusion_map")
    for name, z in zip(("Seebeck", "power factor"), change):
        for pick in (np.argmax, np.argmin):
            i, j = np.unravel_index(pick(z), z.shape)
            print(f"{name}: {z[i, j]:+.1f} % at {radius[j]:.2f} nm, {offset[i]:+.2f} eV")
    print("barriers above 0.3 eV: Seebeck", change[0][offset > 0.29].min().round(1), "to",
          change[0][offset > 0.29].max().round(1))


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


def pore_shapes():
    """Separate pores of four shapes with the same volume: lifetimes, and the power factor against their size."""
    bulk, t, n, phi = te.bulk_silicon_model(), 300, 1e26, 0.05
    s = bulk.state(t, n)
    keep = s.energy > 0.004
    # volume / surface^(3/2), which fixes the ratio of volume to surface at a given volume
    shapes = (("sphere", 1 / (6 * np.sqrt(np.pi)), BLUE), ("cylinder, as high as wide", 1 / (3 * np.sqrt(6 * np.pi)), ORANGE),
              ("cube", 6 ** -1.5, AQUA), ("triangular prism, equal edges", np.sqrt(3) / 4 / (3 + np.sqrt(3) / 2) ** 1.5, GOLD))

    def pore(compactness, radius):
        return te.ConvexPores((compactness ** 2 * 4 / 3 * np.pi * radius ** 3) ** (1 / 3), phi)

    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    a.loglog(s.energy[keep], 1e15 * bulk.lifetime(s)[keep], color=INK, label="phonons and dopants")
    radius = np.geomspace(2, 30, 20)
    reference = float(bulk.solve(t, n).power_factor)
    exact = ("sphere, full solution", lambda r: te.SphericalInclusions(r, phi, 4.05), BLUE, "--")
    for label, build, color, style in [(x, lambda r, c=c: pore(c, r), color, "-") for x, c, color in shapes] + [exact]:
        a.loglog(s.energy[keep], 1e15 / build(4e-9).rate(s)[keep], color=color, ls=style, label=label)
        pf = [float(bulk.with_(build(r * 1e-9)).solve(t, n).power_factor) for r in radius]
        change = 100 * (np.array(pf) / reference - 1)
        b.semilogx(radius, change, color=color, ls=style)
        print(label, "power factor at 2, 4, 10, 30 nm", np.interp([2, 4, 10, 30], radius, change).round(1),
              "lifetime at 0.1 eV", round(float(np.interp(0.1, s.energy[keep], 1e15 / build(4e-9).rate(s)[keep]))))
    a.set(xlabel="Electron energy (eV)", ylabel="Lifetime (fs)", xlim=(0.005, 1), ylim=(5, 2000),
          title="Pores with the volume of a 4 nm sphere")
    b.set_xticks([2, 5, 10, 30], ["2", "5", "10", "30"])
    b.minorticks_off()
    b.set(xlabel="Radius of a sphere with the same volume (nm)", ylabel="Change of the power factor (%)", ylim=(None, 0),
          title="Shape against size")
    fig.suptitle("Silicon at 300 K, 10$^{20}$ cm$^{-3}$, 5 % separate pores, scattering only")
    fig.legend(*a.get_legend_handles_labels(), loc="outside right center", fontsize=9)
    save(fig, "pore_shapes")


def long_pores():
    """Lifetimes for long pores of three cross-sections, and flat pores against the direction of the current."""
    bulk, t, n = te.bulk_silicon_model(), 300, 1e26
    s = bulk.state(t, n)
    keep = s.energy > 0.004
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    a.loglog(s.energy[keep], 1e15 * bulk.lifetime(s)[keep], color=INK, label="phonons and dopants")
    area = np.pi * 10 ** 2
    side = np.sqrt(4 * area / np.sqrt(3))
    for label, shape, size, color in (("round, 10 nm radius", "cylinder", (10,), BLUE),
                                      ("square", "box", (np.sqrt(area), np.sqrt(area)), ORANGE),
                                      ("triangular", "prism", (side, side * np.sqrt(3) / 2), AQUA)):
        rate = te.OrientedInclusions(shape, tuple(x * 1e-9 for x in size) + (np.inf,), 0.05, None).rate(s)
        a.loglog(s.energy[keep], 1e15 / rate[keep], color=color, label=label)
        print(label, "times weaker than phonons and dopants at 0.05, 0.1, 0.3 eV",
              np.interp([0.05, 0.1, 0.3], s.energy[keep], 1 / rate[keep] / bulk.lifetime(s)[keep]).round())
    a.set(xlabel="Electron energy (eV)", ylabel="Lifetime (fs)", xlim=(0.005, 1), ylim=(5, 6000),
          title="Long pores of equal cross-section")
    a.legend(fontsize=9, loc="center right", bbox_to_anchor=(1, 0.4))

    width = np.geomspace(2, 20, 12)
    reference = float(bulk.solve(t, n).conductivity)
    for current, label, color in (("z", "along the pores", AQUA), ("y", "across, onto the narrow side", BLUE),
                                  ("x", "across, onto the wide side", ORANGE)):
        change = [100 * float(bulk.with_(te.OrientedInclusions("box", (w * 1e-9, 5e-9 * w, np.inf), 0.05, None, current=current))
                              .solve(t, n).conductivity) / reference - 100 for w in width]
        b.semilogx(width, change, color=color, label=label)
        print(current, "at 2, 5, 20 nm", np.interp([2, 5, 20], width, change).round(1))
    b.set_xticks([2, 5, 10, 20], ["2", "5", "10", "20"])
    b.minorticks_off()
    b.set_yticks([0, -5, -10, -15], ["0", "−5", "−10", "−15"])
    b.set(xlabel="Thickness of the pores (nm)", ylabel="Change of the conductivity (%)", ylim=(-18, 1),
          title="Flat pores, five times as wide as thick")
    b.legend(fontsize=9, loc="lower right", title="current", title_fontsize=9)
    fig.suptitle("Silicon at 300 K, 10$^{20}$ cm$^{-3}$, 5 % long pores, scattering only")
    save(fig, "long_pores")


def full_band():
    """Silicon with its full band: the density of states, and scattering by weak inclusions."""
    a, points = 5.43e-10, 40
    cell = a / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    full = te.FullBand.from_function(te.silicon_pseudopotential, cell, gap_energy=10.9, mesh=(points,) * 3, energy_max=0.6)
    valleys = te.EllipsoidalBand(0.87, 0.185, 6, 0.5)                               # the masses of the same calculation
    size = ("sphere", (4e-9,), 0.05, 0.015)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    e = np.linspace(0.002, 0.45, 300)
    left.plot(e, valleys.dos(e) / 1e27, color=ORANGE, ls="--", label="six ellipsoids")
    left.plot(e, full.dos(e) / 1e27, color=BLUE, label="full band")
    left.axvline(0.13, color="#777777", lw=1.2, ls=":")
    left.text(0.137, 0.35, "valleys meet at X", fontsize=9)
    left.set(xlabel="Electron energy (eV)", ylabel="Density of states (10$^{21}$ eV$^{-1}$ cm$^{-3}$)", xlim=(0, 0.45),
             ylim=(0, None), title="States")
    left.legend(fontsize=9, loc="upper left")
    s, simple = (te.carrier_state(te.silicon().with_(band=b), 300, 1e26) for b in (full, valleys))
    curves = [("six ellipsoids", simple, te.BornInclusions(*size), ORANGE, "--"),
              ("full band, overlap = 1", s, te.SurfaceInclusions(*size), "#8fc1f5", "-"),
              ("full band", s, te.SurfaceInclusions(*size, overlap=te.silicon_overlap), BLUE, "-")]
    for label, state, inclusions, color, dash in curves:
        rate = np.interp(e, state.energy, inclusions.rate(state))
        right.semilogy(e, rate / 1e12, color=color, ls=dash, label=label)
        print(label, "rate at 0.05, 0.1, 0.2, 0.3, 0.4 eV (1/ps)", np.interp([0.05, 0.1, 0.2, 0.3, 0.4], e, rate / 1e12).round(3))
    right.axvline(0.13, color="#777777", lw=1.2, ls=":")
    right.set(xlabel="Electron energy (eV)", ylabel="Scattering rate (ps$^{-1}$)", xlim=(0, 0.45), ylim=(0.01, 2),
              title="5 % spheres, 4 nm radius, 0.015 eV barrier")
    right.legend(fontsize=9)
    fig.suptitle("Silicon conduction band")
    save(fig, "full_band")


def medium_barriers():
    """Barriers of medium height in silicon: the wave equation on the full band, on six ellipsoids, and the golden rule."""
    a = 5.43e-10
    cell = a / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    full = te.FullBand.from_function(te.silicon_pseudopotential, cell, gap_energy=10.9, mesh=(40,) * 3, energy_max=0.5, levels=16)
    valleys = te.EllipsoidalBand(0.87, 0.185, 6, 0.5)                               # the masses of the same calculation
    s, simple = (te.carrier_state(te.silicon().with_(band=b), 300, 1e26) for b in (full, valleys))
    e, probe = np.linspace(0.01, 0.45, 300), [0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.1), sharey=True)
    for ax, barrier in zip(axes, (0.1, 0.25)):
        size = ("sphere", (4e-9,), 0.05, barrier)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                                         # the golden rule is shown because it fails
            golden = te.SurfaceInclusions(*size, overlap=te.silicon_overlap).rate(s)
        for label, state, rate, color, dash in (
                ("full band, golden rule", s, golden, "#8fc1f5", "-"),
                ("six ellipsoids, wave equation", simple, te.SphericalInclusions(4e-9, 0.05, barrier).rate(simple), ORANGE, "--"),
                ("full band, wave equation", s, te.SurfaceInclusions(*size, method="waves").rate(s), BLUE, "-")):
            curve = np.interp(e, state.energy, rate) / 1e12
            ax.semilogy(e, curve, color=color, ls=dash, label=label)
            print(barrier, label, "rate at", probe, "eV (1/ps)", np.interp(probe, e, curve).round(2))
        ax.axvline(barrier, color="#777777", lw=1.2, ls=":")
        ax.text(barrier + 0.006, 0.55, "height of\nthe barrier", fontsize=9)
        ax.set(xlabel="Electron energy (eV)", xlim=(0, 0.45), ylim=(0.5, 100), title=f"{barrier:g} eV barrier")
    axes[0].set_ylabel("Scattering rate (ps$^{-1}$)")
    axes[1].legend(fontsize=9, loc="upper right")
    fig.suptitle("5 % spheres of 4 nm radius in silicon")
    save(fig, "medium_barriers")


def two_bands():
    """Undoped silicon against measurements, and inclusions that stop holes in a narrow-gap semiconductor."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    t = np.linspace(400, 700, 13)
    model = te.two_band_silicon()
    pairs = np.sqrt(1.5e33 * t ** 3 * np.exp(-1.21 / (te.constants.K_B * t)))        # Morin & Maita (1954), below 700 K
    measured = 100 * te.constants.Q * pairs * (4.0e9 * t ** -2.6 + 2.5e8 * t ** -2.3)
    r = model.solve(t, 0.0)
    a.semilogy(1000 / t, measured, "o", ms=5, mfc="white", mec=INK, label="fit to measurements")
    a.semilogy(1000 / t, r.conductivity, color=BLUE, label="electrons and holes")
    a.semilogy(1000 / t, r.electrons.conductivity, color=ORANGE, ls="--", label="electrons alone")
    a.set(xlabel="1000 / temperature (1/K)", ylabel="Conductivity (S/m)", title="Undoped silicon, nothing fitted")
    a.legend(fontsize=9)
    print("undoped silicon, model over measured at 400, 500, 600, 700 K", (r.conductivity / measured)[::4].round(2))

    masses, gap = (1.0, 0.5), 0.2                                                    # as in arXiv:1904.05603
    path = [te.CustomRate(lambda s, m=m: s.velocity * m * s.temperature / (15e-9 * 300), "phonons") for m in masses]
    parts = [te.Material("narrow gap", te.EllipsoidalBand(m, m), 30.0, carrier=c) for m, c in zip(masses, "np")]
    model = te.TwoBandModel(*(te.TransportModel(m, p) for m, p in zip(parts, path)), gap)
    t = np.linspace(300, 600, 13)
    doping = [te.carrier_density(parts[0].band, 0.0, x) - te.carrier_density(parts[1].band, -gap, x) for x in t]
    plain = model.solve(t, doping)
    film = te.PhenomenologicalFilter(0.2, 1e-22)                                     # nothing passes below the barrier
    for label, other, color, dash in (
            ("separate spheres, stop both carriers", model.with_spheres(3e-9, 0.1, 0.2, 0.2), ORANGE, "-"),
            ("separate spheres, stop holes only", model.with_spheres(3e-9, 0.1, 0.0, 0.2), BLUE, "-"),
            ("closed films, stop holes only", model.with_(holes=[film]), INK, "--")):
        x = other.solve(t, doping)
        b.plot(t, 100 * (x.power_factor / plain.power_factor - 1), color=color, ls=dash, label=label)
        print(label, "at 300, 450, 600 K: power factor", (x.power_factor / plain.power_factor - 1)[::6].round(3), "bipolar heat",
              (x.bipolar_thermal_conductivity / plain.bipolar_thermal_conductivity - 1)[::6].round(3))
    print("bipolar share of the electronic heat", (plain.bipolar_thermal_conductivity / plain.thermal_conductivity)[::6].round(2))
    b.axhline(0, color=INK, lw=0.8)
    b.set(xlabel="Temperature (K)", ylabel="Change of the power factor (%)", title="n-type, gap 0.2 eV, barriers 0.2 eV")
    b.legend(fontsize=9)
    save(fig, "two_bands")


def polar_phonons():
    """GaAs: mobility from the full solution and from the rate out alone, and lifetimes against energy."""
    class OutOnly(te.PolarOpticalPhonons):
        def transfers(self, state):
            return ()

    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    material, t = te.gallium_arsenide(), np.linspace(150, 500, 15)
    full, out = (te.TransportModel(material, [m, te.AcousticPhonons(), te.PiezoelectricPhonons()])
                 for m in (te.PolarOpticalPhonons(), OutOnly()))
    x, y = full.solve(t, 1e20), out.solve(t, 1e20)
    a.semilogy(t, x.mobility * 1e4, color=BLUE, label="Boltzmann equation solved over all energies")
    a.semilogy(t, y.mobility * 1e4, color=ORANGE, ls="--", label="every collision counted as a full loss")
    a.errorbar([300], [8550], [350], color=INK, capsize=4, lw=2, label="measured")
    a.set(xlabel="Temperature (K)", ylabel="Mobility (cm$^2$ V$^{-1}$ s$^{-1}$)", title="Pure GaAs")
    a.set_yticks([2000, 5000, 10000, 20000, 50000], ["2000", "5000", "10000", "20000", "50000"])
    a.minorticks_off()
    a.legend(fontsize=9)
    print("GaAs 300 K: full, out only", [round(float(m.solve(300, 1e20).mobility * 1e4)) for m in (full, out)])
    s = full.state(300, 1e20)
    keep = (s.energy > 1e-4) & (s.energy < 0.2)
    for model, color, ls, label in ((full, BLUE, "-", "loss of current"), (out, ORANGE, "--", "time between collisions")):
        b.semilogy(1000 * s.energy[keep], 1e15 * model.lifetime(s)[keep], color=color, ls=ls, label=label)
    b.axvline(1000 * material.polar_phonon_energy, color="#777777", lw=1, ls=":")
    b.annotate("phonon energy", (1000 * material.polar_phonon_energy, 700), xytext=(5, 0), textcoords="offset points", fontsize=9)
    b.set(xlabel="Electron energy (meV)", ylabel="Lifetime (fs)", title="GaAs at 300 K")
    b.set_yticks([100, 200, 300, 500, 700], ["100", "200", "300", "500", "700"])
    b.minorticks_off()
    b.legend(fontsize=9, loc="upper right")
    save(fig, "polar_phonons")


def compounds():
    """Cold GaAs with and without piezoelectric scattering, and PbTe against the density of electrons."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    polar, acoustic, piezo = te.PolarOpticalPhonons(), te.AcousticPhonons(), te.PiezoelectricPhonons()
    t = np.geomspace(40, 300, 24)
    for mechanisms, color, ls, label in (([polar, acoustic, piezo], BLUE, "-", "all phonons"),
                                         ([polar, acoustic], ORANGE, "--", "without piezoelectric scattering")):
        r = te.TransportModel(te.gallium_arsenide(), mechanisms).solve(t, 1e19)
        a.loglog(t, r.mobility * 1e4, color=color, ls=ls, label=label)
    a.plot([77], [210e3], "o", color=INK, ms=6, label="purest sample of 1970, measured")
    a.errorbar([300], [8550], [350], color=INK, capsize=4, lw=2)
    a.set(xlabel="Temperature (K)", ylabel="Mobility (cm$^2$ V$^{-1}$ s$^{-1}$)", title="Pure GaAs")
    a.set_xticks([50, 77, 150, 300], ["50", "77", "150", "300"])
    a.set_xticks([], minor=True)
    a.legend(fontsize=9)

    n = np.geomspace(1e22, 1e26, 17)
    pbte = te.lead_telluride(300)
    for material, color, ls, label in ((pbte, BLUE, "-", "nothing fitted"),
                                       (pbte.with_(acoustic_deformation_potential=22, valence_deformation_potential=22),
                                        ORANGE, "--", "acoustic potential fitted, 22 eV")):
        model = te.TransportModel(material, [polar, acoustic, te.IonizedImpurities()])
        b.semilogx(n / 1e6, model.solve(300, n).mobility * 1e4, color=color, ls=ls, label=label)
        print("PbTe", label, (model.solve(300, np.array([1e22, 1e24, 1e25, 1e26])).mobility * 1e4).round())
    b.plot([1e16], [1900], "o", color=INK, ms=6, label="measured")
    b.errorbar([1e19], [1600], [120], color=INK, capsize=4, lw=2)                          # Hall 1335 to 1550, over 0.9
    b.plot([1e20], [610], "o", color=INK, ms=6)                                            # Hall about 550
    b.set(xlabel=CM3, ylabel="Mobility (cm$^2$ V$^{-1}$ s$^{-1}$)", title="n-type PbTe at 300 K", ylim=(0, 3500))
    b.legend(fontsize=9, loc="lower left")
    save(fig, "compounds")


def doped_lattice():
    """What dopants leave of the lattice thermal conductivity of silicon at 300 K, and the rates behind it."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    pure, density = te.silicon_phonons(300), np.logspace(23.5, 27, 36)
    electrons, holes = te.bulk_silicon_model(), te.TransportModel(te.silicon_holes(), te.AcousticPhonons())
    for model, element, color, name in ((electrons, "P", BLUE, "phosphorus"), (holes, "B", ORANGE, "boron")):
        share = [pure.with_dopants(model.state(300, n), element).total / pure.total for n in density]
        a.semilogx(density / 1e6, share, color=color, label=name)
        carriers = [pure.with_carriers(model.state(300, n)).total / pure.total for n in density]
        a.semilogx(density / 1e6, carriers, color=color, ls=":", lw=1.4)
        print(name, "at 1e19, 1e20, 1e21", np.interp([25, 26, 27], np.log10(density), share).round(3),
              "carriers only", np.interp([25, 26, 27], np.log10(density), carriers).round(3))
    a.plot([1e20, 1e21], [0.60, 0.20], "D", ms=6, mfc="white", mec=BLUE)
    a.plot([1e20, 1e21], [0.40, 0.10], "D", ms=6, mfc="white", mec=ORANGE)
    a.plot([7e18], [101 / 132], "o", ms=6, color=BLUE)
    a.plot([3e20], [46 / 148], "o", ms=6, color=ORANGE)
    a.plot([], [], "o", ms=6, color="#777777", label="measured")
    a.plot([], [], "D", ms=6, mfc="white", mec="#777777", label="first principles")
    a.plot([], [], ls=":", lw=1.4, color="#777777", label="free carriers alone")
    a.set(xlabel=CM3, ylabel="Share of the lattice conductivity left", title="Doped silicon, 300 K", ylim=(0, 1.05))
    a.legend(fontsize=9, loc="lower left")

    state, material = electrons.state(300, 1e26), te.silicon()
    f = pure.frequency / 1e12
    for branch, ls in ((1, "--"), (3, "-")):
        use = np.flatnonzero(pure.branch == branch)
        use = use[np.argsort(f[use])]
        rate = pure.carrier_rate(state)[use] / 1e9
        b.loglog(f[use], pure.speed[use] / pure.mean_free_path[use] / 1e9, color=INK, ls=ls)
        b.loglog(f[use][rate > 0], rate[rate > 0], color=BLUE, ls=ls)
    x, first = np.unique(f, return_index=True)
    for element, color in (("P", "#777777"), ("B", ORANGE)):
        b.loglog(x, pure.point_defect_rate(te.dopant_variance(element, 1e26, material))[first] / 1e9, color=color)
    for text, color in (("undoped silicon", INK), ("free electrons", BLUE), ("phosphorus atoms", "#777777"),
                        ("boron atoms", ORANGE)):
        b.plot([], [], color=color, label=text)
    b.set(xlabel="Phonon frequency (THz)", ylabel="Scattering rate (10$^9$ s$^{-1}$)",
          title="10$^{20}$ dopants per cm$^3$, 300 K", xlim=(0.15, 16), ylim=(0.1, 3e3))
    b.set_xticks([0.2, 0.5, 1, 2, 5, 10], ["0.2", "0.5", "1", "2", "5", "10"])
    b.set_xticks([], minor=True)
    b.legend(fontsize=9, loc="upper left")
    save(fig, "doped_lattice")


def lattice():
    """Lattice thermal conductivity of silicon with spherical pores, and what they do to ZT."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    t = np.linspace(300, 1200, 19)
    bulk = [te.silicon_phonons(x) for x in t]
    a.semilogy(t, [s.total for s in bulk], color=INK, label="no pores")
    a.semilogy([400, 600, 800, 1000, 1200], [98.9, 61.9, 42.2, 31.2, 25.7], "o", ms=6, mfc="white", mec=INK,
               label="no pores, measured")
    for radius, color in ((20e-9, BLUE), (4e-9, ORANGE)):
        pores = te.PorousLattice("sphere", (radius,), 0.05)
        a.semilogy(t, [pores.conductivity(s) for s in bulk], color=color, label=f"5 % pores of {radius * 1e9:.0f} nm radius")
        few = np.array([300, 600, 900, 1200])
        walks = [pores.walk(te.silicon_phonons(x), walkers=16000) for x in few]
        mean, error = [w[0].mean() for w in walks], [w[1].mean() / np.sqrt(3) for w in walks]
        a.errorbar(few, mean, error, fmt="s", ms=5, color=color, mfc="white")
        print(f"{radius * 1e9:.0f} nm: walk at 300..1200 K", np.round(mean, 1), "+-", np.round(error, 1), "formula",
              [round(pores.conductivity(te.silicon_phonons(x)), 1) for x in few])
    a.plot([], [], "s", ms=5, color="#777777", mfc="white", label="random walk")
    a.set(xlabel="Temperature (K)", ylabel="Lattice thermal conductivity (W m$^{-1}$ K$^{-1}$)", title="Undoped silicon",
          ylim=(8, 300))
    a.legend(fontsize=9, ncol=2)

    temperature, density, radius = 800, np.geomspace(2e25, 6e26, 25), np.geomspace(1.5e-9, 60e-9, 14)
    model, pure = te.bulk_silicon_model(), te.silicon_phonons(temperature)
    phonons = [pure.with_dopants(model.state(temperature, n), "P") for n in density]
    plain = model.solve(temperature, density)
    bulk = np.array([s.total for s in phonons])
    zt = plain.zt(bulk)
    best = zt.max()
    print("bulk: best ZT", best.round(3), "at", density[zt.argmax()], "lattice", bulk[zt.argmax()].round(1),
          "pure", round(pure.total, 1))
    curves = []
    for r in radius:
        pores = te.PorousLattice("sphere", (r,), 0.05)
        left = pores.diffusive_factor[0]
        porous = model.with_(te.SphericalInclusions(r, 0.05, 4.05)).solve(temperature, density)
        kappa = np.array([pores.conductivity(s) for s in phonons])
        zt = porous.zt(kappa / left)
        curves.append([(kappa / bulk)[zt.argmax()], left * porous.power_factor.max() / plain.power_factor.max(),
                       zt.max() / best])
    curves = np.array(curves)
    for column, color, label in ((2, INK, "best $ZT$"), (1, BLUE, "highest power factor"),
                                 (0, ORANGE, "lattice thermal conductivity")):
        b.semilogx(radius * 1e9, curves[:, column], color=color, label=label)
        print(label, "at", (radius[[0, 5, 13]] * 1e9).round(1), "nm", curves[[0, 5, 13], column].round(2))
    print("best ZT without pores", best.round(3))
    b.axhline(1, color="#777777", lw=0.8)
    b.set(xlabel="Pore radius (nm)", ylabel="Relative to silicon without pores", title="5 % porosity, P-doped, 800 K",
          ylim=(0, None))
    b.set_xticks([2, 5, 10, 20, 50], ["2", "5", "10", "20", "50"])
    b.set_xticks([], minor=True)
    b.legend(fontsize=9)
    save(fig, "lattice")


def dense_pores():
    """Closely packed holes: calculated and measured heat conduction, and what they do to electrons, heat and ZT."""
    from holey_silicon import FILMS, calculate
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.3))
    with ProcessPoolExecutor() as pool:
        films = list(pool.map(calculate, FILMS))
        porosity = np.array([0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5])
        curves = np.array(list(pool.map(_dense, porosity)))
    neck = np.array([f[2] - f[3] for f in FILMS], dtype=float)
    neck[5] *= 0.94                                                                    # two films have nearly the same neck
    for x, (_, _, walks) in zip(neck, films):
        a.plot([x, x], [walks[0], walks[-1]], color=BLUE, lw=5, alpha=0.3, solid_capstyle="round")
    a.plot(neck, [w[0] for _, _, w in films], "o", ms=8, mfc="white", mec=BLUE, mew=2, label="calculated")
    a.plot([], [], color=BLUE, lw=5, alpha=0.3, label="with up to 6 nm of dead silicon under the surfaces")
    a.plot(neck, [f[5] * f[6] for f in FILMS], "D", ms=8, color=ORANGE, label="measured")
    a.set(xscale="log", yscale="log", xlabel="Smallest distance between holes (nm)", ylim=(0.6, 60),
          ylabel="Thermal conductivity (W m$^{-1}$ K$^{-1}$)", title="Silicon films with holes, 300 K")
    a.set_xticks([15, 25, 50, 100], ["15", "25", "50", "100"])
    a.set_xticks([], minor=True)
    a.set_yticks([1, 3, 10, 30], ["1", "3", "10", "30"])
    a.legend(fontsize=9, loc="upper left")
    x = np.concatenate([[0], porosity])
    curves = np.concatenate([np.ones((1, 4)), curves])
    names = ("best $ZT$", "electrical conductivity", "volume factor alone", "lattice thermal conductivity")
    for j, (color, name) in enumerate(zip((INK, BLUE, "#777777", ORANGE), names)):
        b.plot(x, curves[:, j], color=color, lw=2 if j != 2 else 1.2, ls="--" if j == 2 else "-", label=name)
        print(name, np.round(curves[:, j], 3))
    b.set(xlabel="Porosity", ylabel="Relative to silicon without pores", ylim=(0, None), xlim=(0, 0.5),
          title="Long round pores 34 nm apart, P-doped, 800 K")
    b.legend(fontsize=9)
    save(fig, "dense_pores")


def _dense(porosity, pitch=34e-9, temperature=800):
    """Best ZT, conductivity at the same doping, volume factor and lattice conductivity, over those without pores."""
    model, density = te.bulk_silicon_model(), np.geomspace(5e25, 3e26, 7)
    phonons = [te.silicon_phonons(temperature).with_dopants(model.state(temperature, n), "P") for n in density]
    pores = te.PorousLattice("cylinder", (pitch * np.sqrt(porosity / np.pi), np.inf), porosity)
    bulk, porous = model.solve(temperature, density), pores.transport(model, temperature, density)
    heat, left = np.array([s.total for s in phonons]), np.array([pores.conductivity(s, method="walk") for s in phonons])
    zt = porous.zt(left)
    i = zt.argmax()
    return (zt[i] / bulk.zt(heat).max(), (porous.conductivity / bulk.conductivity)[i], pores.diffusive_factor[0],
            (left / heat)[i])


def grain_barriers():
    """Barriers at grain boundaries: what passes, and what filtering brings with and without exchange of energy with phonons."""
    silicon, model, where = te.silicon(), te.bulk_silicon_model(), (500, 3e26)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    e = np.linspace(0.002, 0.6, 300)
    for barrier, label, color in ((te.GrainBarrier(0.15, 8e-9), "0.15 eV, 8 nm wide", BLUE),
                                  (te.GrainBarrier.from_traps(3e17, 1e26, 11.7), "trapped charge, 0.17 eV", ORANGE),
                                  (te.GrainBarrier(0.66, 0.7e-9), "0.66 eV, 0.7 nm wide", AQUA)):
        axes[0].plot(e, barrier.transmission(silicon.band, e), color=color, label=label)
    axes[0].set(xlabel="Energy (eV)", ylabel="Share of electrons that pass", title="Barriers in silicon", ylim=(0, 1))
    axes[0].legend(fontsize=9)
    size, crystal, barrier = np.logspace(np.log10(5e-9), np.log10(2e-6), 25), model.solve(*where), te.GrainBarrier(0.15, 5e-9)
    for exchange, label, color, style in ((True, "electrons exchange energy with phonons", BLUE, "-"),
                                          (False, "electrons keep their energy", ORANGE, "--")):
        r = [te.PolycrystalModel(model, x, barrier, energy_exchange=exchange).solve(*where) for x in size]
        for ax, key in ((axes[1], "seebeck"), (axes[2], "power_factor")):
            ratio = np.array([float(getattr(x, key) / getattr(crystal, key)) for x in r])
            ax.semilogx(size * 1e9, ratio, color=color, ls=style, label=label)
            print(key, label, np.interp([20, 50, 100, 1000], size * 1e9, ratio).round(2), "at 20, 50, 100, 1000 nm")
    path = te.PolycrystalModel(model, 1e-7, barrier).energy_relaxation_length(*where)
    print(f"energy relaxation length {path * 1e9:.1f} nm")
    for ax, title in ((axes[1], "Seebeck coefficient"), (axes[2], "Power factor")):
        ax.axhline(1, color="#777777", lw=0.8)
        ax.set_xticks([5, 20, 100, 500, 2000], ["5", "20", "100", "500", "2000"])
        ax.set_xticks([], minor=True)
        ax.set(xlabel="Distance between boundaries (nm)", ylabel="Relative to a crystal", title=title, ylim=(0, None))
    axes[1].legend(fontsize=9, loc="lower left")
    save(fig, "grain_barriers")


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


def electron_collisions():
    """Mobility and Lorenz number of silicon with and without collisions between electrons."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    alone = te.bulk_silicon_model()
    both, n = alone.with_(te.ElectronElectronCollisions()), np.logspace(21, 27, 25)
    for t, color in ((300, BLUE), (500, ORANGE), (800, AQUA)):
        x, y = alone.solve(t, n), both.solve(t, n)
        share = 100 * y.mobility / x.mobility
        a.semilogx(n / 1e6, share, color=color, label=f"{t} K")
        print(t, "K: mobility left (%) at", n[share.argmin()] / 1e6, share.min().round(1))
        if t == 300:
            b.semilogx(n / 1e6, x.lorenz * 1e8, color=ORANGE, ls="--", label="without")
            b.semilogx(n / 1e6, y.lorenz * 1e8, color=BLUE, label="with collisions between electrons")
    a.axhline(100, color="#777777", lw=0.8)
    a.set(xlabel=CM3, ylabel="Mobility left (%)", title="What collisions between electrons leave", ylim=(88, 101))
    a.legend(fontsize=9, loc="lower left")
    b.set(xlabel=CM3, ylabel="Lorenz number (10$^{-8}$ V$^2$ K$^{-2}$)", title="n-type silicon, 300 K", ylim=(0.8, 2.5))
    b.legend(fontsize=9, loc="upper left")
    save(fig, "electron_collisions")


def hall_factor():
    """Silicon against doping at 300 K, and GaAs against temperature from the full solution and with a relaxation time."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    n = np.logspace(19.3, 27, 45)
    a.semilogx(n / 1e6, te.bulk_silicon_model().solve(300, n).hall_factor, color=BLUE, label="model")
    a.plot([3.5e13, 1.1e14, 3.5e14, 1.6e15], [1.148, 1.144, 1.125, 1.095], "o", color=INK, ms=5, label="measured")   # Kirnas
    for x, y in (([7e16, 1.5e17], 1.0), ([1e18, 1e19], 1.3), ([1e20, 5e20], 0.9)):              # del Alamo & Swanson, abstract
        a.plot(x, [y, y], color=ORANGE, lw=5, alpha=0.7, solid_capstyle="butt",
               label="dopant atoms per Hall electron, measured" if y == 1.0 else None)
    a.axhline(1, color="#777777", lw=0.8)
    a.set(xlabel=CM3, ylabel="Hall factor", title="n-type silicon, 300 K", ylim=(0.8, 1.6))
    a.legend(fontsize=9, loc="upper left")

    t, phonons = np.linspace(250, 400, 7), [te.PolarOpticalPhonons(), te.AcousticPhonons(), te.PiezoelectricPhonons()]
    full = te.TransportModel(te.gallium_arsenide(), phonons)
    single = te.TransportModel(te.gallium_arsenide(), te.CustomRate(lambda s: sum(m.rate(s) for m in phonons)))
    b.plot(t, full.solve(t, 1e20).hall_factor, color=BLUE, label="Boltzmann equation solved over all energies")
    b.plot(t, single.solve(t, 1e20).hall_factor, color=ORANGE, ls="--", label="every collision counted as a full loss")
    b.plot([253, 272, 283, 305, 315, 320, 337, 348, 361, 368, 381, 388, 404],                     # Rode (1975)
           [1.219, 1.207, 1.200, 1.185, 1.178, 1.171, 1.158, 1.146, 1.133, 1.123, 1.113, 1.106, 1.097], "o", color=INK, ms=5,
           label="measured")
    b.set(xlabel="Temperature (K)", ylabel="Hall factor", title="Pure GaAs", ylim=(1, 1.65))
    b.legend(fontsize=9, loc="upper right")
    save(fig, "hall_factor")


def device():
    """A generator of silicon with pores: efficiency and power against the length of the legs, with and without contacts."""
    from silicon_generator import COLD, CONTACTS, HOT, best_couple, with_contacts
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    plain, porous = best_couple()[0], best_couple(4e-9)[0]
    length = np.geomspace(0.1e-3, 20e-3, 24)
    for (name, contacts), color in zip(CONTACTS.items(), (INK, BLUE, ORANGE)):
        best = [with_contacts(porous, x, **contacts).max_efficiency(HOT, COLD) for x in length]
        a.semilogx(length * 1e3, [100 * r.efficiency for r in best], color=color, label=name)
        b.loglog(length * 1e3, [r.power for r in best], color=color, label=name)
    a.axhline(100 * plain.max_efficiency(HOT, COLD).efficiency, color="#777777", lw=1.2, ls="--",
              label="no pores, ideal contacts")
    a.set(ylabel="Best efficiency (%)", ylim=(0, 6.5), title="n-p pair of silicon with 5 % pores, 1100 to 300 K")
    b.set(ylabel="Power at the best efficiency (W/cm$^2$)", ylim=(1, 600), title="The same pair")
    b.set_yticks([1, 10, 100], ["1", "10", "100"])
    for ax in (a, b):
        ax.set_xlabel("Length of the legs (mm)")
        ax.set_xticks([0.1, 0.3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
        ax.set_xticks([], minor=True)
        ax.legend(fontsize=9, loc="upper left" if ax is a else "upper right")
    save(fig, "device")


if __name__ == "__main__":
    for draw in (bands, fermi_level, screening, lifetimes, sample, pores, pore_shapes, long_pores, aligned_bands, ellipsoid,
                 valley, sic_filtering, inclusion_map, filtering, lorenz, full_band, medium_barriers, two_bands, lattice,
                 doped_lattice, dense_pores, polar_phonons, compounds, grain_barriers, hall_factor,
                 electron_collisions, device):
        draw()
