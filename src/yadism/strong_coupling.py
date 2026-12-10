r"""Running of the strong coupling from the theory card.

yadism itself is agnostic about the value of :math:`\alpha_s`, as the
coefficient functions are stored order by order.  The running coupling is only
needed

- to join the orders when a |PDF| is applied to the output
  (:meth:`yadism.output.Output.apply_pdf_theory`), and
- for contributions which are not polynomial in :math:`\alpha_s`, such as the
  small-x resummed coefficient functions
  (:mod:`yadism.coefficient_functions.smallx`).
"""

import numpy as np
from eko.couplings import Couplings, couplings_mod_ev
from eko.io import dictlike, runcards, types
from eko.matchings import Atlas, nf_default
from eko.quantities.heavy_quarks import MatchingScales


class StrongCoupling:
    r"""Strong coupling in the flavor number scheme of the theory card.

    Parameters
    ----------
    couplings : eko.couplings.Couplings
        coupling evolution
    atlas : eko.matchings.Atlas
        matching scales, used to determine the number of active flavors in a
        |VFNS|
    nf_ff : int or None
        number of active flavors in a |FFNS|; ``None`` for a |VFNS|
    """

    def __init__(self, couplings, atlas, nf_ff=None):
        self.couplings = couplings
        self.atlas = atlas
        self.nf_ff = nf_ff

    @classmethod
    def from_theory(cls, theory):
        """Build from a theory card.

        Parameters
        ----------
        theory : dict
            theory runcard; the perturbative order of the running is
            ``PTOEKO``, if present, and ``PTO`` otherwise

        Returns
        -------
        StrongCoupling
            created object
        """
        # In mixed schemes (e.g. FONLL-B) the order of the coefficient functions,
        # PTO, differs from the one of the evolution, PTOEKO, which is the one
        # used downstream (pineko) to compute the coupling.
        if theory.get("PTOEKO") is not None:
            theory = {**theory, "PTO": theory["PTOEKO"]}
        new_eko_theory = runcards.Legacy(theory=theory, operator={}).new_theory
        method = runcards.Legacy.MOD_EV2METHOD.get(theory["ModEv"], theory["ModEv"])
        method = dictlike.load_enum(types.EvolutionMethod, method)
        method = couplings_mod_ev(method)
        masses = [mq**2 for mq, _ in new_eko_theory.heavy.masses]
        thresholds_ratios = np.power(new_eko_theory.heavy.matching_ratios, 2)
        sc = Couplings(
            couplings=new_eko_theory.couplings,
            order=new_eko_theory.order,
            method=method,
            masses=masses,
            hqm_scheme=new_eko_theory.heavy.masses_scheme,
            thresholds_ratios=thresholds_ratios.tolist(),
        )
        atlas = Atlas(
            matching_scales=MatchingScales(masses * thresholds_ratios),
            origin=(theory["Qref"] ** 2, theory["nfref"]),
        )
        fns = theory["FNS"]
        if "FFNS" in fns or "FFN0" in fns:
            nf_ff = theory["NfFF"]
        elif fns == "ZM-VFNS":
            nf_ff = None
        else:
            raise ValueError(f"Scheme '{fns}' not recognized.")
        return cls(sc, atlas, nf_ff)

    def nf(self, mu2):
        r"""Return the number of active flavors.

        Parameters
        ----------
        mu2 : float
            renormalization scale squared :math:`\mu_R^2`

        Returns
        -------
        int
            number of active flavors
        """
        if self.nf_ff is not None:
            return self.nf_ff
        return nf_default(mu2, self.atlas)

    def a_s(self, mu2, nf=None):
        r"""Compute :math:`a_s(\mu_R^2) = \alpha_s(\mu_R^2)/(4\pi)`.

        Parameters
        ----------
        mu2 : float
            renormalization scale squared :math:`\mu_R^2`
        nf : int or None
            number of active flavors; if ``None`` it is determined by the
            flavor number scheme

        Returns
        -------
        float
            :math:`a_s(\mu_R^2)`
        """
        if nf is None:
            nf = self.nf(mu2)
        return self.couplings.a_s(mu2, nf_to=nf)

    def alpha_s(self, mu2, nf=None):
        r"""Compute :math:`\alpha_s(\mu_R^2)`.

        Parameters
        ----------
        mu2 : float
            renormalization scale squared :math:`\mu_R^2`
        nf : int or None
            number of active flavors; if ``None`` it is determined by the
            flavor number scheme

        Returns
        -------
        float
            :math:`\alpha_s(\mu_R^2)`
        """
        return 4.0 * np.pi * self.a_s(mu2, nf)
