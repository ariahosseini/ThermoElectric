"""ThermoElectric: transport of electrons and heat in bulk and nanostructured thermoelectric materials."""
from . import constants, datasets, effective_medium, io, published
from .bands import Band, EllipsoidalBand, TabulatedBand
from .carriers import (
    CarrierState,
    carrier_density,
    carrier_state,
    debye_length,
    fermi_level,
    screening_length,
    total_density,
)
from .device import Couple, DeviceResult, Leg, constant_property_efficiency, device_zt
from .electrostatics import AlignedBands, AlignedLayer, align_layer, align_sphere
from .fermi import fermi_dirac, fermi_integral, fermi_window
from .filtering import PhenomenologicalFilter, best_threshold, ideal_filtering
from .fitting import FitResult, fit_conductivity
from .fullband import (
    FullBand,
    SurfaceInclusions,
    TransportTensors,
    silicon_overlap,
    silicon_pseudopotential,
    transport_tensors,
)
from .lattice import PhononSpectrum, PorousLattice, dopant_variance, silicon_germanium_phonons, silicon_phonons
from .materials import (
    IntervalleyPhonon,
    Material,
    SoftPhonon,
    gallium_arsenide,
    lead_telluride,
    silicon,
    silicon_carbide,
    silicon_germanium,
    silicon_holes,
)
from .polycrystal import GrainBarrier, GrainEquation, GrainLayer, PolycrystalModel
from .scattering import *  # noqa: F401,F403
from .scattering import __all__ as _scattering
from .transport import TransportModel, TransportResult, bulk_silicon_model, coefficients, combine_bands
from .two_bands import TwoBandModel, TwoBandResult, two_band_silicon

__version__ = "2.3.0"

__all__ = ["AlignedBands", "AlignedLayer", "Band", "CarrierState", "Couple", "DeviceResult", "EllipsoidalBand", "FitResult",
           "FullBand", "GrainBarrier", "GrainEquation", "GrainLayer", "IntervalleyPhonon", "Leg", "Material",
           "PhenomenologicalFilter", "PhononSpectrum", "PolycrystalModel", "PorousLattice", "SoftPhonon", "SurfaceInclusions",
           "TabulatedBand", "TransportModel", "TransportResult", "TransportTensors", "TwoBandModel", "TwoBandResult",
           "align_layer", "align_sphere", "best_threshold", "bulk_silicon_model", "carrier_density", "carrier_state",
           "coefficients", "combine_bands", "constant_property_efficiency", "constants", "datasets", "debye_length",
           "device_zt", "dopant_variance", "effective_medium", "fermi_dirac", "fermi_integral", "fermi_level", "fermi_window",
           "fit_conductivity", "gallium_arsenide", "ideal_filtering", "io", "lead_telluride", "published", "screening_length",
           "silicon", "silicon_carbide", "silicon_germanium", "silicon_germanium_phonons", "silicon_holes", "silicon_overlap",
           "silicon_phonons", "silicon_pseudopotential", "total_density", "transport_tensors", "two_band_silicon", *_scattering]

_RENAMED = {     # names of version 1 and their replacements
    "analytical_dos": "EllipsoidalBand(...).dos", "analytical_group_velocity": "EllipsoidalBand(...).velocity",
    "band_gap": "Material.band_gap", "band_structure": "io.read_eigenval", "electron_density": "io.read_doscar",
    "carrier_concentration": "io.read_measurements and io.smooth", "electrical_properties": "TransportModel.solve",
    "fermi_distribution": "fermi_dirac and fermi_window", "fermi_self_consistent": "fermi_level",
    "group_velocity": "TabulatedBand", "filtering_effect": "ideal_filtering", "phenomenological": "PhenomenologicalFilter",
    "matthiessen": "TransportModel, which adds the rates", "calculate_phonon_lifetime": "AcousticPhonons",
    "calculate_screened_coulomb_lifetime": "IonizedImpurities",
    "calculate_screened_coulomb_lifetime_brook_herring": "IonizedImpurities",
    "calculate_unscreened_coulomb_lifetime": "IonizedImpurities",
    "calculate_inf_cylinder_scattering": "CylindricalInclusions", "tau_spherical": "SphericalInclusions",
}


def __getattr__(name):
    if name in _RENAMED:
        raise AttributeError(f"{name} belongs to version 1. In version 2 use {_RENAMED[name]}; see CHANGELOG.md")
    raise AttributeError(f"module 'ThermoElectric' has no attribute {name!r}")
