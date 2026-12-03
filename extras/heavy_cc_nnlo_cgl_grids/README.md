# Grids of the massive charged-current NNLO coefficient functions

The grids in `src/yadism/coefficient_functions/heavy/cc_nnlo/grids` hold the $O(a_s^2)$ massive
charged-current coefficient functions of Caola, Gambuti and Link
([arXiv:2606.21702](https://arxiv.org/abs/2606.21702)) for one heavy quark in the final state.
They are produced here with the code of the authors,
[ccdis-massive-nnlo](https://github.com/martinlink00/ccdis-massive-nnlo) (GPL-3.0-or-later),
version 1.3.0. The layout and normalisation of the files are described in `produce_grids.py`.

1. Clone that code, check out `v1.3.0` and build it with its own `configure` and `make`
   (it needs a Fortran compiler and LHAPDF).
2. Build the shared library with the C interface `capi.f90`:

   ```sh
   make CGL=/path/to/ccdis-massive-nnlo
   ```

3. Compute the grids (a few seconds) and copy them into the package:

   ```sh
   python produce_grids.py 8
   cp yadism_grids/*.npy ../../src/yadism/coefficient_functions/heavy/cc_nnlo/grids/
   ```

The reference values in `tests/yadism/cf/test_cc_nnlo_grids.py` are direct calls to the same library
at points between the nodes.

The reference values in `tests/yadism/cf/test_cc_nnlo_kernels.py`, which compare the heavy charged-current
channels of yadism with that code at LO, NLO and NNLO, are written by `python produce_test_reference.py`.
Rerun it, and `produce_grids.py`, whenever the version of the code changes.
