"""Select the corrector from the isotope and acquisition parameters."""
import logging
from isocor.base import InterfaceMSCorrector
from isocor.correctors.single_tracer_ms import LowResMetaboliteCorrector, HighResMetaboliteCorrector
from isocor.correctors.generalized import GeneralizedMetaboliteCorrector

logger = logging.getLogger(__name__)


class MetaboliteCorrectorFactory(object):
    """Return a metabolite corrector for the specified acquisition.

    A scalar tracer selects specialized single-tracer MS correction.
    A mapping supplied as tracers selects GeneralizedMetaboliteCorrector;
    its remaining keyword arguments follow that class's constructor.
    The two forms are mutually exclusive. The returned object exposes
    the correction interface appropriate to its measurement representation.

    Args:
        formula (str): elemental formula of the metabolite moiety (e.g. "C3H7O6P")
        inchi (str): InChI of the metabolite (e.g. "InChI=1/C6H12O6/c7-1-2-3(8)4(9)5(10)6(11)12-2/
            h2-11H,1H2/t2-,3-,4+,5-,6+/m1/s1" for alpha- D -glucopyranose).
            Note that the InChI might represents the metabolite moiety (e.g. a fragment
            ion) or the metabolite, hence its formula may differ from :py:attr:`~formula`.
        tracer (str): the isotopic tracer (e.g. "13C")
        label (str): metabolite abbreviation (e.g. "G3P")
        data_isotopes (dict): isotopic data with mass and abundance
            as in :py:attr:`~LabelledChemical.DEFAULT_ISODATA` (default values)
        derivative_formula (str): elemental formula of the derivative moiety (default:
            no derivative)
        tracer_purity (list): proportion of each isotope of the tracer element (metabolite moiety)
            The list must have the same length as the list of isotopes for the relevant
            isotope in :py:attr:`~data_isotopes`. Must be normalized to one.
            Default is perfect purity.
        correct_NA_tracer (bool): flag to correct tracer natural abundance or not.
            If set to True, tracer elements of the metabolite moiety will be
            corrected for the natural isotopic abundance of the tracer.
            Note that tracer elements from the derivative moiety will always be
            corrected at natural abundance (by definition of a derivative moiety).
            Default is False.
        resolution (int): resolution of the mass spectrometer (e.g. "1e4");
            default "None" (low-resolution).
        mz_of_resolution (int): m/z at which the resolution was measured (e.g. "400").
            This is **not** the m/z of the metabolite.
        resolution_formula_code (str): code for the resolution formula you wish to use to compute
            the correction limit among the presets: "orbitrap" (default), "ft-icr", and "constant".
            This formula depends on your mass spectrometer.
        charge (int): charge state of the metabolite (e.g. "-2").

    Raises:
        ValueError: wrong input
        ImproperUsageError: incoherent input
    """
    def __new__(cls, formula, tracer=None, *, tracers=None, **kwargs):
        # Structured acquisition parameters select the general model, including
        # single-tracer MS/MS. A scalar tracer selects the dedicated MS kernels.
        if tracers is not None:
            if tracer is not None:
                raise ValueError("Specify tracer or tracers, not both.")
            return GeneralizedMetaboliteCorrector(formula, tracers, **kwargs)
        if tracer is None:
            raise ValueError("Specify an isotopic tracer or tracers.")
        corrector = None
        # Gather common parameters and set default values
        label = kwargs.pop("label", None)
        inchi = kwargs.pop("inchi", None)
        data_isotopes = kwargs.pop("data_isotopes", None)
        derivative_formula = kwargs.pop("derivative_formula", None)
        tracer_purity = kwargs.pop("tracer_purity", None)
        correct_NA_tracer = kwargs.pop("correct_NA_tracer", False)
        # Gather up parameters used for specific correctors
        resolution = kwargs.pop("resolution", None)
        charge = kwargs.pop("charge", None)
        mz_of_resolution = kwargs.pop("mz_of_resolution", None)
        resolution_formula_code = kwargs.pop("resolution_formula_code", "orbitrap")
        # Choose a corrector
        if resolution is None and mz_of_resolution is None:
            logger.debug("MetaboliteCorrectorFactory chose to use a"
                         " LowResMetaboliteCorrector for %s.", formula)
            corrector = LowResMetaboliteCorrector(formula, tracer, label=label,
                                                  data_isotopes=data_isotopes,
                                                  derivative_formula=derivative_formula,
                                                  tracer_purity=tracer_purity,
                                                  correct_NA_tracer=correct_NA_tracer,
                                                  inchi=inchi, charge=charge)
        elif resolution and mz_of_resolution and charge:
            logger.debug("MetaboliteCorrectorFactory chose to use a"
                         " HighResMetaboliteCorrector for %s.", formula)
            try:
                corrector = HighResMetaboliteCorrector(formula, tracer, resolution, mz_of_resolution,
                                                       label=label,
                                                       data_isotopes=data_isotopes,
                                                       derivative_formula=derivative_formula,
                                                       tracer_purity=tracer_purity,
                                                       correct_NA_tracer=correct_NA_tracer,
                                                       resolution_formula_code=resolution_formula_code,
                                                       charge=charge,
                                                      inchi=inchi,
                                                      max_peaks=kwargs.pop("max_peaks", 200000))
            except InterfaceMSCorrector.ImproperUsageError as reason:
                logger.warning("Improper usage of HighResMetaboliteCorrector "
                               "by MetaboliteCorrectorFactory."
                               " Falling back to LowResMetaboliteCorrector."
                               " Reason: %s", reason)
                corrector = LowResMetaboliteCorrector(formula, tracer, label=label,
                                                      data_isotopes=data_isotopes,
                                                      derivative_formula=derivative_formula,
                                                      tracer_purity=tracer_purity,
                                                      correct_NA_tracer=correct_NA_tracer,
                                                      inchi=inchi, charge=charge)
        else:
            message = "MetaboliteCorrectorFactory was unable to select a" \
                      " correction strategy. Please check your inputs."
            logger.error(message)
            raise ValueError(message)
        # Warn user if a parameter some parameters were not utilized
        if kwargs:
            msg = "Unused parameters: {}. Maybe a typo?".format(str(kwargs))
            logger.error(msg)
            raise ValueError(msg)
        return corrector
