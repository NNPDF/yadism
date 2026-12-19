r"""This module contains the main loop for the DIS calculations.

There are two ways of using ``yadism``:

* ``Runner``: this class provides a runner that get the *theory* and
  *observables* descriptions as input and manage the whole observables'
  calculation process
* ``run_dis``: a function that wraps the construction of a ``Runner`` object
  and calls the proper method to get the requested output

.. todo::
    decide about ``run_dis`` and document it properly in module header
"""

import copy
import inspect
import io
import logging
import time

import numpy as np
import rich
import rich.align
import rich.box
import rich.console
import rich.markdown
import rich.panel
import rich.progress
from eko import basis_rotation as br
from eko import matchings
from eko.interpolation import InterpolatorDispatcher, XGrid
from eko.quantities.heavy_quarks import MatchingScales

from . import hell, log, observable_name
from .coefficient_functions.coupling_constants import CouplingConstants
from .esf import scale_variations as sv
from .input import compatibility
from .output import Output
from .sf import StructureFunction as SF
from .strong_coupling import StrongCoupling
from .xs import CrossSection as XS

logger = logging.getLogger(__name__)


class Runner:
    """Wrapper to compute a process.

    Parameters
    ----------
    theory : dict
        Dictionary with the theory parameters for the evolution (currently
        including PDFSet and DIS process indication).
    observables : dict
        DIS parameters: process description, kinematic specification for the
        requested output.

    Notes
    -----
    For a full description of the content of `theory` and `dis_observables`
    dictionaries read ??.

    .. todo::
        * reference on theory template
        * detailed description of dis_observables entries
    """

    strict_nans = False
    """Raise on non-finite output instead of replacing it with 0.0."""

    banner = rich.align.Align(
        rich.panel.Panel.fit(
            inspect.cleandoc(r"""  __     __       _ _
                     \ \   / /      | (_)
                      \ \_/ /_ _  __| |_ ___ _ __ ___
                       \   / _` |/ _` | / __| '_ ` _ \
                        | | (_| | (_| | \__ \ | | | | |
                        |_|\__,_|\__,_|_|___/_| |_| |_|
                """),
            rich.box.SQUARE,
            padding=1,
            style="magenta",
        ),
        "center",
    )

    def __init__(self, theory: dict, observables: dict):
        # snapshot the inputs: the calculation is lazy, and they are stored
        # in the output as its reference
        theory = copy.deepcopy(theory)
        observables = copy.deepcopy(observables)
        # normalize the switch of the small-x resummation, also in the card
        # which is saved with the output
        if "smallx_res" in theory:
            theory["smallx_res"] = hell.parse_switch(theory["smallx_res"])
        new_theory, new_observables = compatibility.update(theory, observables)

        # Store inputs
        self._theory = new_theory
        self._observables = new_observables

        # Setup eko stuffs
        xgrid = XGrid(
            self._observables["interpolation_xgrid"],
            self._observables["interpolation_is_log"],
        )
        interpolator = InterpolatorDispatcher(
            xgrid, self._observables["interpolation_polynomial_degree"], mode_N=False
        )

        # Non-eko theory
        coupling_constants = CouplingConstants.from_dict(theory, self._observables)
        pto = new_theory["PTODIS"]
        pto_evol = new_theory["PTO"]
        sv_manager = sv.ScaleVariations(
            order=pto,
            interpolator=interpolator,
            activate_ren=new_theory["RenScaleVar"],
            activate_fact=new_theory["FactScaleVar"],
        )

        # small-x resummation: the resummed coefficient functions are not
        # polynomial in the strong coupling, so we need to compute it here
        smallx_res = hell.parse_switch(new_theory.get("smallx_res", 0))
        strong_coupling = None
        if smallx_res:
            if not hell.is_active():
                raise RuntimeError(
                    "smallx_res > 0 requires yadism.hell.configure(...) before running"
                )
            if pto < 1:
                raise ValueError(
                    "Small-x resummation has to be matched at least to NLO (PTODIS >= 1)"
                )
            if pto >= 3:
                logger.warning(
                    "Small-x resummation is performed in the Q0MSbar scheme, which differs"
                    " from MSbar starting from N3LO: N3LO+NLL results are in a mixed scheme."
                )
            strong_coupling = StrongCoupling.from_theory(theory)
            # yadism does not know about the maximum number of flavors of the
            # PDFs and of the coupling: in a VFNS it activates a flavor at
            # its threshold in any case. Whoever joins the orders downstream
            # (pineko) honors them instead, while the resummed contribution
            # already contains the coupling and the HELL coefficient with
            # the number of flavors used here.
            if theory["FNS"] == "ZM-VFNS":
                caps = [
                    int(theory[k])
                    for k in ("MaxNfPdf", "MaxNfAs")
                    if theory.get(k) is not None
                ]
                for kins in self._observables["observables"].values():
                    for kin in kins:
                        nf = strong_coupling.nf(kin["Q2"])
                        if caps and nf > min(caps):
                            raise ValueError(
                                f"At Q2={kin['Q2']:g} GeV^2 there are {nf} active"
                                " flavors, more than MaxNfPdf/MaxNfAs ="
                                f" {min(caps)}: with small-x resummation the"
                                " number of flavors of the coefficient functions"
                                " and of the coupling has to be the one used"
                                " downstream. Move the threshold of the heavy"
                                " quark above the kinematics (e.g. ktThr), or"
                                " raise MaxNfPdf and MaxNfAs."
                            )
        logger.info("Small-x resummation: %s", "NLL" if smallx_res else "off")
        # In FONLL the massless and the asymptotic pieces are only used above the
        # matching scale of the heavy quark, which is active (massless) or
        # treated asymptotically, respectively, if the combination applies a
        # step function there (DAMP = 0 or 1; with DAMP = -1 they are used
        # everywhere). Below that scale the resummation can then be skipped
        # if it is not available.
        fonll_q2min = 0.0
        if (
            smallx_res
            and theory["FNS"].startswith("FONLL-")
            and theory.get("DAMP") in (0, 1)
        ):
            ihq = theory["NfFF"] + (1 if "FFN0" in theory["FNS"] else 0)
            if 4 <= ihq <= 6 and (
                "FFN0" in theory["FNS"] or new_theory["FONLLParts"] == "massless"
            ):
                fl = "cbt"[ihq - 4]
                # the physical threshold: the normalized card moved it
                fonll_q2min = (theory[f"k{fl}Thr"] * theory[f"m{fl}"]) ** 2

        # Initialize structure functions
        masses = np.power([new_theory["mc"], new_theory["mb"], new_theory["mt"]], 2)
        thresholds_ratios = np.power(
            [new_theory["kcThr"], new_theory["kbThr"], new_theory["ktThr"]], 2
        )
        managers = dict(
            interpolator=interpolator,
            threshold=matchings.Atlas(
                matching_scales=MatchingScales(list(masses * thresholds_ratios)),
                origin=(new_theory["Q0"] ** 2, new_theory["nf0"]),
            ),
            coupling_constants=coupling_constants,
            sv_manager=sv_manager,
            strong_coupling=strong_coupling,
        )
        
        # The n3lo_cf_variations are ordered as (C2g, C2q, CLg, CLq)
        # If only one number is passed, all are set to that
        if isinstance(theory["n3lo_cf_variation"], int):
            theory["n3lo_cf_variation"] = (theory["n3lo_cf_variation"], theory["n3lo_cf_variation"], theory["n3lo_cf_variation"], theory["n3lo_cf_variation"])
            
        # pass theory params
        theory_params = dict(
            pto=pto,
            pto_evol=pto_evol,
            scheme=theory["FNS"],
            nf_ff=theory["NfFF"],
            ZMq=(new_theory["ZMc"], new_theory["ZMb"], new_theory["ZMt"]),
            m2hq=masses,
            TMC=theory["TMC"],
            target=new_observables["TargetDIS"],
            GF=theory["GF"],
            M2W=theory["MW"] ** 2,
            M2target=theory["MP"] ** 2,
            fonllparts=new_theory["FONLLParts"],
            n3lo_cf_variation=theory["n3lo_cf_variation"],
            smallx_res=smallx_res,
            fonll_q2min=fonll_q2min,
        )
        logger.info(
            "PTO: %d, PTO@evolution: %d, process: %s",
            pto,
            pto_evol,
            new_observables["prDIS"],
        )
        self.configs = RunnerConfigs(theory=theory_params, managers=managers)
        logger.info("FNS: %s, NfFF: %d", theory["FNS"], theory["NfFF"])
        logger.info(
            "projectile: %s, target: {Z: %g, A: %g}",
            new_observables["ProjectileDIS"],
            *new_observables["TargetDIS"].values(),
        )

        self.observables = {}
        for obs_name, kins in self._observables["observables"].items():
            on = observable_name.ObservableName(obs_name)
            if on.kind in observable_name.xs:
                obs = XS(on, self)
            else:
                # TODO use get_sf?
                obs = SF(on, self)
            # read kinematics
            obs.load(kins)
            self.observables[obs_name] = obs

        # output console
        if log.silent_mode:
            file = io.StringIO()
        else:
            file = None
        self.console = rich.console.Console(file=file)
        log.setup(self.console)
        # ==============================
        # Initialize output
        # ==============================
        self._output = Output()
        self._output.theory = theory
        self._output.observables = observables
        self._output.update(interpolator.to_dict())
        self._output["pids"] = br.flavor_basis_pids
        self._output["projectilePID"] = coupling_constants.obs_config["projectilePID"]
        self._hell_generation = None
        if smallx_res:
            # the variant of the resummation is a setting of the library and
            # not of the theory card: keep track of it
            self._output["smallx"] = hell.info()
            # the resummed contributions contain the coupling: store the
            # values which are used, as reference for whoever joins the orders
            q2s = sorted(
                {
                    float(kin["Q2"])
                    for kins in self._observables["observables"].values()
                    for kin in kins
                }
            )
            self._output["smallx"]["alphas"] = [
                [q2, float(strong_coupling.alpha_s(q2))] for q2 in q2s
            ]
            # the library is a process-global, and it is called only later
            self._hell_generation = hell.generation()

    def get_sf(self, obs_name):
        """Return associated SF object."""
        if obs_name.name not in self.observables:
            self.observables[obs_name.name] = SF(obs_name, self)
        return self.observables[obs_name.name]

    def drop_cache(self):
        """Drop the whole cache for all observables.

        This preserves final results, since they are not part of the
        cache.
        """
        for obs in self.observables.values():
            if isinstance(obs, SF):
                obs.drop_cache()

    def replace_nans_with_0(self, out):
        """Replace any NaNs in output with 0.0

        The small-x (i.e. large eta) limit is not addressed in LeProHQ because
        the high energy limit of the polarized case is not known and that is the
        main purpose of LeProHQ. As a result LeProHQ may return NaNs in the
        small-x limit, which this function replaces with 0.0.

        Note that the value of x where this plays a role is below the
        experimental regime and thus this does not affect the description of
        data, but only e.g. the grids used for the FIATLUX photon computation.

        The replacements are counted and reported once per observable, together
        with the kinematic points where they occurred. If :attr:`strict_nans` is
        set, a non-finite value raises instead: replacing it with zero hides a
        failing coefficient function behind a plausible-looking number.

        Raises
        ------
        ValueError
            if :attr:`strict_nans` is set and any non-finite value is found
        """

        out2 = copy.deepcopy(out)

        # Loop through each observable in the dictionary
        for observable, points in out2.items():
            # Skip the keys that are not an observable
            if not observable_name.ObservableName.is_valid(observable):
                continue

            # Number of non-finite values replaced and the points where they occur
            replaced = 0
            affected = []

            # Loop over the kinematic points
            for point in points:
                # If there is no point, skip it
                if point is None:
                    continue
                replaced_at_point = 0
                # Loop over each perturbative order
                for values in point.orders.values():
                    # `values` is a tuple containing the computed values and the integration error
                    for tup in range(2):
                        # Set any NaN or inf values in the array to 0
                        mask = ~np.isfinite(values[tup])
                        replaced_at_point += np.count_nonzero(mask)
                        values[tup][mask] = 0.0
                if replaced_at_point > 0:
                    replaced += replaced_at_point
                    affected.append(f"[{point.x}, {point.Q2}]")

            if replaced == 0:
                continue
            where = f"{len(affected)} point(s), [x,Q2] = {', '.join(affected)}"
            if self.strict_nans:
                raise ValueError(
                    f"{observable}: {replaced} non-finite values at {where}"
                    " (strict_nans is set)"
                )
            logger.critical(
                "%s: %d NaNs are encountered and set to zero at %s!",
                observable,
                replaced,
                where,
            )

        return out2

    def get_result(self):
        """Compute coefficient functions grid for requested kinematic points.

        Returns
        -------
        :obj:`Output`
            output object, it will store the coefficient functions grid
            (flavour, interpolation-index) for each requested kinematic
            point (x, Q2)

        Raises
        ------
        RuntimeError
            if small-x resummation is active and the |HELL| library has been
            configured again after the creation of the runner
        """
        generation = getattr(self, "_hell_generation", None)
        if generation is not None and generation != hell.generation():
            raise RuntimeError(
                "The configuration of the HELLx library (e.g. the variant of the"
                " resummation) changed after this runner has been created: the"
                " result would not correspond to what the output declares."
                " Create a new runner."
            )
        self.console.print(self.banner)

        # precomputing the plan of calculation
        precomputed_plan = {}
        printable_plan = []
        for name, obs in self.observables.items():
            if name in self._observables["observables"].keys():
                precomputed_plan[name] = obs
                printable_plan.append(
                    f"- {name} at {len(self._observables['observables'][name])} pts"
                )

        self.console.print(rich.markdown.Markdown("## Plan"))
        self.console.print(rich.markdown.Markdown("\n".join(printable_plan)))

        # running the calculation
        self.console.print(rich.markdown.Markdown("## Calculation"))
        self.console.print("yadism took off! please stay tuned ...")
        start = time.time()

        with rich.progress.Progress(transient=True, console=self.console) as progress:
            task = progress.add_task(
                "Starting...",
                total=sum(len(obs) for obs in precomputed_plan.values()),
            )

            for name, obs in precomputed_plan.items():
                # init slots
                results = [None] * len(obs)
                Q2 = None

                # compute
                for idx, elem in sorted(
                    enumerate(obs.elements), key=lambda indexed: indexed[1].Q2
                ):
                    # if we're changing Q2, drop cache
                    if Q2 is not None and Q2 != elem.Q2:
                        self.drop_cache()
                    Q2 = elem.Q2

                    results[idx] = elem.get_result()
                    progress.update(
                        task,
                        description=f"Computing [bold green]{name}",
                        advance=1,
                    )

                self.drop_cache()
                self._output[name] = results

        end = time.time()
        diff = end - start
        self.console.print(f"[cyan]took {diff:.2f} s")

        out = copy.deepcopy(self._output)
        out = self.replace_nans_with_0(out)
        return out


class RunnerConfigs:
    """Runner Configuration."""

    def __init__(self, theory, managers):
        self.theory = theory
        self.managers = managers

    def __getattribute__(self, name):
        managers = object.__getattribute__(self, "managers")
        if name == "managers":
            return managers
        if name in managers:
            return self.managers[name]

        theory = object.__getattribute__(self, "theory")
        if name == "theory":
            return theory
        if name in theory:
            return theory[name]

        return super().__getattribute__(name)
