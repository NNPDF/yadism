r"""Small-x (high-energy) resummation of coefficient functions.

The resummed contributions :cite:`Bonvini:2016wki,Bonvini:2017ogt` are
provided by the external library |HELL|, see :mod:`yadism.hell`.  They are
defined as the all-order resummed coefficient function minus its expansion up
to the fixed order of the calculation, so they are simply added on top of the
fixed order kernels.

Since they are not polynomial in :math:`\alpha_s`, they are stored - with the
coupling :math:`\alpha_s(Q^2)` of the theory card already included - together
with the :math:`\mathcal{O}(\alpha_s^0)` contributions.
"""

from . import kernels
