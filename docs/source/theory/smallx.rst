Small-x resummation
===================

At small :math:`x` the perturbative coefficient functions are logarithmically
enhanced, :math:`\alpha_s^k \ln^{j}(1/x)/x`, and the fixed order expansion
becomes unstable. These logarithms can be resummed to all orders, and yadism
can include the |NLL| resummation of the |DIS| coefficient functions
:cite:`Bonvini:2016wki,Bonvini:2017ogt` as provided by the external library
|HELL| (see :mod:`yadism.hell` and ``extras/hell/README.md`` on how to connect
the library).

Matching to fixed order
-----------------------

The resummed result is matched additively to the fixed order: for a
calculation at :math:`\text{N}^n\text{LO}` we add

.. math::
    \Delta_n C_{a,i}(x, \alpha_s) = C_{a,i}^{\rm res}(x, \alpha_s)
    - \sum_{k=1}^{n} \alpha_s^k C_{a,i}^{{\rm res},(k)}(x)

i.e. the resummed coefficient function minus its expansion up to the order of
the calculation (:eqref:`2.11` of :cite:`Bonvini:2017ogt`). The matching order
:math:`n` is the one of the coefficient functions (``PTODIS``).

At |NLL| only the singlet sector is affected: the resummation contributes to
the gluon and to the pure singlet quark channel of :math:`F_2` and :math:`F_L`,
which are related by the color-charge relation

.. math::
    \Delta_n C_{a,q} = \frac{C_F}{C_A} \Delta_n C_{a,g}

while the non-singlet coefficient functions, and hence the massless
:math:`F_3`, are untouched. The resummed kernels couple to the partons exactly
as their fixed order counterparts, see :doc:`../theory/coeff-funcs`.

Heavy quarks
------------

The treatment of heavy quarks follows Sec. 2.1 of :cite:`Bonvini:2017ogt`, and
it provides the ingredients to construct |FONLL| from the usual building
blocks:

- in a scheme where the heavy quark is not active (|FFNS|) the resummed
  massive coefficient functions :math:`\Delta_n\tilde c_{a,i}(m)` are added to
  the heavy quark contribution. For |NC| they read

  .. math::
      (g_V^2 + g_A^2) \Delta_n\tilde c_{a,i}(m) + g_A^2 \Delta_n\tilde c_{a,i}^{ax}(m)

  where the second term is only relevant for Z exchange and vanishes for
  massless quarks;
- for |CC| one of the two quarks coupling to the W boson is massive and the
  other one massless, and also :math:`F_3` receives a (singlet) resummed
  contribution. The coefficient functions are convoluted at the rescaled
  variable :math:`\chi = x (1 + m^2/Q^2)`, as the fixed order ones. Since the
  latter are only available up to |NLO|, the resummation of the massive |CC|
  coefficient functions (and of their massless limit) is matched at most to
  |NLO|, whatever the order of the calculation;
- the massless limit of the former (FFN0), i.e. the double counting term of
  |FONLL|, is given by (:eqref:`2.46` of :cite:`Bonvini:2017ogt`)

  .. math::
      \Delta_n\tilde c_{2,i}(m) &\to \Delta_n c_{2,i}(0) + \Delta_n K_{hi}(m)\\
      \Delta_n\tilde c_{L,i}(m) &\to \Delta_n c_{L,i}(0)

  where :math:`\Delta_n c_{a,i}(0)` is the massless coefficient function of a
  single flavor and :math:`\Delta_n K_{hi}` is the resummed matching function
  of the heavy quark, which depends logarithmically on :math:`m^2/Q^2`. In
  |CC| only half of the matching function enters, since either the heavy quark
  or the heavy anti-quark is produced,

  .. math::
      \Delta_n\tilde c_{2,i}^{CC}(m) &\to \Delta_n c_{2,i}(0) + \Delta_n K_{hi}(m)/2\\
      \Delta_n\tilde c_{L,i}^{CC}(m) &\to \Delta_n c_{L,i}(0)\\
      \Delta_n\tilde c_{3,i}^{CC}(m) &\to - \Delta_n K_{hi}(m)/2

  with the sign of :math:`F_3` referring to the production of a heavy quark;
- in the scheme where the heavy quark is active and massless the (massless)
  resummed coefficient functions are computed with one more flavor.

In all cases the coupling and the |HELL| tables refer to the number of active
flavors of the scheme, and the matching order is the one of each building block
(e.g. in |FONLL|-B the massive coefficient functions are matched to |NNLO|, and
everything else to |NLO|); the asymptotic terms are never matched beyond the
order of the coefficient functions.

Implementation
--------------

The resummed contribution depends on :math:`\alpha_s(Q^2)` to all orders, so
it can not be stored as the coefficient of a power of the coupling. Instead,
yadism computes the running coupling from the theory card
(:class:`yadism.strong_coupling.StrongCoupling`), in the scheme with the number
of active flavors of the coefficient function, and stores
:math:`\Delta_n C_{a,i}(x, \alpha_s(Q^2))` together with the
:math:`\mathcal{O}(\alpha_s^0)` contributions.

.. warning::

    As a consequence, an output computed with ``smallx_res = 1`` is only valid
    for the strong coupling of the theory card it has been computed with, and
    the coupling can not be changed when applying |PDF| (or in the PineAPPL
    grid). :meth:`yadism.output.Output.apply_pdf_theory` and the other
    ``apply_pdf`` methods raise an error if a different coupling is given;
    nothing can prevent it for an exported PineAPPL grid. The reference are
    the values of :math:`\alpha_s(Q^2)` which have been used, stored in the
    output (``smallx``, entry ``alphas``), and not the theory card attached to
    it, which could be edited. They are identified by the exact value of
    :math:`Q^2`, and a theory card is applied without taking the square root
    of the scale, since points next to a flavor threshold would otherwise be
    attributed to the wrong side. Since the coupling is almost continuous at
    a threshold, the number of active flavors at each :math:`Q^2` is stored
    as well (entry ``nf``), and a theory card with a different number is
    refused. Coefficient functions, coupling and these checks share a single
    definition of the thresholds
    (:func:`yadism.strong_coupling.matching_scales`), so that a point which is
    exactly at a threshold is on the same side everywhere.

The resummation is activated by the theory card entry ``smallx_res``:

- ``0`` (default): no resummation,
- ``1``: |NLL| resummation.

Any other value is rejected (the strings ``"0"`` and ``"1"`` are accepted and
converted, as eko does).

Uncertainty of the resummation
------------------------------

|HELL| provides a second variant of the resummation, based on the so-called
:math:`LL'` anomalous dimension (the approach of :cite:`Bonvini:2017ogt`), which
differs from the default by subleading logarithms. It is selected with
``yadism.hell.configure(..., llp=True)`` and the difference between the two
variants can be used as an estimate of the uncertainty of the resummation.

The variant is a setting of the library and not of the theory card: it is
recorded, together with the version of |HELL|, in the entry ``smallx`` of the
output and in the metadata ``yadism_smallx`` of the exported PineAPPL grid, so
that the two kinds of grids can be told apart. Since the library is a global
setting of the process while the calculation is lazy, a
:class:`yadism.runner.Runner` created with one configuration refuses to
compute after the library has been configured again.

Limitations
-----------

- |HELL| provides the resummation at :math:`\mu_F = \mu_R = Q` only: scale
  variations are **not** applied to the resummed contribution.
- The resummation has to be matched at least to |NLO|.
- The resummation is performed in the :math:`Q_0\overline{\rm MS}` scheme,
  which coincides with :math:`\overline{\rm MS}` up to |NNLO|. At |N3LO| the
  two differ, so a |N3LO| + |NLL| calculation is in a mixed scheme.
- |HELL| tabulates a finite range in :math:`\alpha_s` for each number of
  flavors: kinematic points at too low (or too high) :math:`Q^2` raise an
  error. The only exception are the massless and asymptotic building blocks
  of |FONLL| below the matching scale of their heavy quark, when the
  combination discards them there (``DAMP`` equal to 0 or 1 in the theory
  card): no resummed contribution is added and a warning is logged. With
  ``DAMP = -1`` these contributions are kept by the combination, and the
  error is raised. The same holds for an asymptotic building block whose
  heavy quark mass is not covered by the tables.
- The |HELL| tables start at :math:`x = 10^{-9}`: below, the tabulated part
  of the resummed contribution is frozen and not extrapolated (a warning is
  logged).
- Massive |NC| coefficient functions and matching functions can only be
  matched to |NLO| and |NNLO|; massive |CC| ones are always matched to |NLO|.
- The massive |HELL| tables only cover charm- and bottom-like masses: no
  resummed contribution is added for the top quark (a warning is logged).
  For charm and bottom a mass outside the tables is an error; since |HELL|
  identifies the hard scale through its own running coupling, this can also
  happen for values of :math:`\alpha_s(M_Z)` far from 0.118. The coverage is
  only required if the contribution does not vanish, i.e. if the boson
  couples to the heavy quark and, for the massive coefficient functions,
  above the production threshold.
- In the |ZM-VFNS| yadism activates a flavor at its threshold irrespectively
  of ``MaxNfPdf`` and ``MaxNfAs``: a resummed calculation with kinematic
  points above such a limit is refused, since the resummed contribution would
  contain a coupling with more flavors than the one used to join the orders.
  The same holds when a theory card is applied to a resummed output
  (:meth:`yadism.output.Output.apply_pdf_theory`), also for the varied
  renormalization scale :math:`\xi_R^2 Q^2`, and when it is exported: the
  card has to switch the resummation on and to allow the flavors of the
  output.
- A resummed term which is skipped because |FONLL| discards it is recorded in
  the output (``smallx``, entry ``discarded``): a theory card which would keep
  it (``DAMP = -1``, or a lower matching scale) is refused.
- With target mass corrections the structure functions are needed at
  interpolation nodes below the physical point. If the massive channel of a
  heavy quark is closed at the physical point but open at such a node, and
  the mass is not covered by the tables there, the calculation stops although
  the contribution vanishes. This can only happen when charm or bottom leave
  the tables, i.e. for :math:`\alpha_s(M_Z)` far from 0.118.
- In |FONLL|-B the double counting term is computed as prescribed in Sec.
  2.2.3 of :cite:`Bonvini:2017ogt`, i.e. with :math:`\Delta_1 K_{hi}`, on top
  of the fixed order asymptotic term, which retains the mass logarithms at
  :math:`O(\alpha_s^2)`. The :math:`O(\alpha_s^2)` term of
  :math:`\Delta_1 K_{hi}` contains the small-x limit of the same logarithms,
  which are thus subtracted twice. This is an open point, to be settled with
  the authors of |HELL|; |FONLL|-C is not concerned.
- The axial contribution to the massive |NC| :math:`F_L` is used as provided
  by |HELL|; the :math:`O(\alpha_s^2)` term of its expansion does not
  reproduce the fixed order coefficient at small :math:`x`.
- The small-x resummation of the intrinsic heavy quark contributions is not
  included.
- Polarized structure functions are not available.
