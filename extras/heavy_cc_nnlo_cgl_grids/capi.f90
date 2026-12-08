!-- C interface to the coefficient functions of ccdis-massive-nnlo, to call them from Python (produce_grids.py).
!-- The parameters of that code live in module variables (mod_params): one configuration is active at a time.
module ccdis_capi
  use iso_c_binding
  use mod_types
  use mod_params
  use mod_coeff_fcts, only: get_ci
  implicit none
  private
  public :: ccdis_init, ccdis_get_ci, ccdis_nlumi

contains

  !-- mq_in: pole mass of the heavy quark [GeV]; nh_in: weight of the heavy-quark-loop (n_h) terms;
  !-- proc_in: process, as the option -proc_id of the program (4: one massive quark in the final state).
  !-- Every other parameter keeps its default.
  subroutine ccdis_init(mq_in, nh_in, proc_in) bind(C, name="ccdis_init")
    real(c_double), value :: mq_in, nh_in
    integer(c_int), value :: proc_in

    call get_params()
    mc      = mq_in
    nh_eval = nh_in
    proc_id = proc_in
    call set_params()
  end subroutine ccdis_init

  !-- The O(as^iord) coefficient functions at one partonic point, with (as/2pi)^iord stripped.
  !--   channel : as the option -isolate_channel: 1 nsq, 2 nsqb, 3 ps, 4 gluon
  !--   xhat    : partonic momentum fraction, in (0,1)
  !--   Q2, mur : [GeV^2], [GeV]; mur is the renormalisation (= factorisation) scale
  !--   res     : res(piece, sf, lumi): piece 1 = coefficient of delta(1-xhat), 2 = regular + plus, 3 = plus alone;
  !--             sf 1 = c2, 2 = cL, 3 = c3; lumi = index of the parton luminosity, 1..nlumi
  subroutine ccdis_get_ci(iord, channel, xhat, Q2, mur, res) bind(C, name="ccdis_get_ci")
    integer(c_int), value :: iord, channel
    real(c_double), value :: xhat, Q2, mur
    real(c_double), intent(out) :: res(3, 3, nlumi)
    real(dp) :: c2(-1:1,1,nlumi), cL(-1:1,1,nlumi), c3(-1:1,1,nlumi)

    isolate_channel = channel
    call get_ci(iord, proc_id, xhat, Q2, 1, [mur], c2, cL, c3)
    isolate_channel = 0
    res(:, 1, :) = c2(:, 1, :)
    res(:, 2, :) = cL(:, 1, :)
    res(:, 3, :) = c3(:, 1, :)
  end subroutine ccdis_get_ci

  integer(c_int) function ccdis_nlumi() bind(C, name="ccdis_nlumi")
    ccdis_nlumi = nlumi
  end function ccdis_nlumi

end module ccdis_capi
