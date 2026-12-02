Target Mass Corrections
=======================

For the theory behind |TMC|\ s, see :doc:`/theory/TMC`.

One can enable TMCs with the ``TMC`` flag in the input runcard, with multiple options:

- **TMC: 0 (Disabled)**:
  No target mass corrections are applied and the |SF|\ s are evaluated at :math:`(x,Q^2)`.
- **TMC: 1 (APFEL)**:
  The |APFEL|" formalism is used (see :cite:`nnpdf-1.0`). This is the expression
  above with the :math:`g_2` term dropped, i.e. only the shifted
  structure function and the :math:`h_2` convolution are kept.
- **TMC: 2 (Approx)**:
  The approximation mentioned above is used to speed up the calculation. The
  convolutions are replaced by a simple evaluation of the bare structure
  function at :math:`\xi_N`, so no convolution is required.
- **TMC: 3 (Exact)**:
  The full expression above is used, including both the :math:`h_2` and the
  :math:`g_2` convolutions.

.. _tmc-diagram:

Implementation
--------------

Similar to how the TMC corrected structure functions are defined on top of the bare ones, the
structures in the code form an intermediate block between the class :class:`~yadism.sf.StructureFunction`
and the actual calculator :class:`~yadism.esf.esf.EvaluatedStructureFunction` - in a sense they are the replacement for the latter.

:class:`~yadism.sf.StructureFunction` is the manager. It holds a reference to its parent runner,
such that it is also able to access its :class:`~yadism.sf.StructureFunction` siblings (``FL_TMC`` also
requires terms built from the bare ``F2``). It instantiates
:class:`~yadism.esf.tmc.EvaluatedStructureFunctionTMC` according to the ``TMC`` flag, as opposed to
its TMC-less sibling :class:`~yadism.esf.esf.EvaluatedStructureFunction`.

The hierarchy is shown in the following diagram:

.. figure:: ../../_assets/yadism_TMC_structure.png
   :width: 100%
   :alt: Structure of SF, ESF_TMC and ESF objects for target mass corrections

   Each ``SF`` holds both its ESF_TMC (orange) and the bare ESFs (blue) in its
   cache. The ESF_TMC only requests bare ESFs through ``SF.get_esf``, and only
   the bare ESFs reach the rest of yadism.

A bare ESF is computed only the first time it is requested; later requests are
cache look-ups. With ``TMC = 0`` the ESF_TMC layer is skipped and the SF creates
the bare ESF at :math:`(x, Q^2)` directly.

Reading the diagram top to bottom:

1. The **Runner** asks every :class:`~yadism.sf.StructureFunction` (``SF``) to
   load the requested kinematics.
2. The ``SF`` creates, for each requested point, an ``ESFTMC`` (if ``TMC != 0``)
   or a plain ``ESF`` (if ``TMC == 0``). This object is what ends up in
   ``SF.esfs`` and is returned to the user, always at the requested
   :math:`(x, Q^2)`.
3. The ``ESFTMC`` does no perturbative computation itself, it only asks the ``SF``
   for *bare* ESFs (``use_raw=True``) at the shifted point :math:`(\xi_N, Q^2)`
   and, for the :math:`h_2`/:math:`g_2` convolutions, at the grid points
   :math:`(x_j, Q^2)`. Requests for a different kind are forwarded to the sibling ``SF`` through the runner.
4. The bare **ESF** objects contract coefficient functions with the
   interpolation basis; this is the expensive step, and the reason for caching.

Caching
-------
A TMC-corrected structure function is built from bare structure functions at other points. Computing
a bare strucure function is expensive, and the same bare value is often needed many times:

- :math:`F_2^{\mathrm{TMC}}(x, Q^2)` needs the bare :math:`F_2` at the shifted point :math:`(\xi_N, Q^2)`.
- In the APFEL and exact modes, it also needs the convolutions :math:`h_2` and
  :math:`g_2`. These need the bare :math:`F_2` at each interpolation-grid point
  :math:`x_j` (at the same :math:`Q^2`).
- Different requested points with the same :math:`Q^2` need the same grid points.
  Also, :math:`F_L^{\mathrm{TMC}}` needs the bare :math:`F_2` in addition to the bare :math:`F_L`.

We need to cache these values, because each of these quantities would be recomputed every time,
which is redundant because we know they use the same (global) interpolation points.

Caching is managed at the level of :class:`~yadism.sf.StructureFunction` (``SF``), while the values are
kept at the level of ``ESF``, so the ``SF`` is just routing the caller to the correct instance of
``ESF`` to ask for values:

- The ``SF`` instantiates an ``ESFTMC``, and for each one it calls ``SF.get_esf(kind, kinematics)`` on its parent ``SF``.
  It appends this to ``self.esfs`` at load time, i.e. in ``self.load()`` (these are the observables to be computed).
  For ``F_L`` or ``F_3`` corrections it can ask for a different kind, which it reaches through the parent ``runner``.
- The ``SF`` checks whether an ``ESF`` already exists. If yes, it returns it without recomputing, and if no, it is
  created, registered in the cache, and returned. The cache key is :math:`(x, Q^2, \texttt{use\_tmc})`,
  so the TMC-corrected object at a point and the bare object at the same point never collide
  (see the cache keys in the diagram above).

References
----------
- Review of TMCs and the formulae used here: :cite:`Schienbein:2007gr`, :cite:`Goharipour:2020gsw`, :cite:`tmc-georgi`
- Nuclear targets: :cite:`Ruiz:2023ize`
- Polarized structure functions: :cite:`Accardi:2008pc`, :cite:`Khanpour:2017cha`, :cite:`Hekhorn:2024jdh`
- Dynamical higher twist in PDF fits: :cite:`Ball:2025xgq`, :cite:`Cerutti:2025yji`, :cite:`Owens:2012bv`
