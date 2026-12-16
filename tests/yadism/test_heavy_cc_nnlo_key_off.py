"""With the theory key ``CC_NNLO_massive_CGL`` off, heavy CC structure functions are those of master.

The massive CC NNLO coefficient functions of :cite:`Caola:2026kvl` come with a rewrite of the heavy CC
kernels in the channel structure of the light ones (non-singlet even and odd, gluon, singlet). With the
key off (or absent, as in every existing theory card) yadism must give exactly what it gave before.

The test runs yadism in the FFNS with n_f = 3, and in its massless limit FFN0 (whose CC kernels have been
rewritten in the same way), for F2, FL and F3 of charm, for a neutrino and an antineutrino beam, and compares
each perturbative order, scale logarithms included, with values of yadism master. To keep the reference
short, the operators (a matrix over partons and x-grid) are contracted with a fixed toy PDF, different for
every parton.

REFERENCE (FFNS) and REFERENCE_FFN0 were printed by running this file as a script in a checkout of yadism
master at 4ca38baf:

    python tests/yadism/test_heavy_cc_nnlo_key_off.py

If a later change on master moves the heavy CC results on purpose, rerun it there and update REFERENCE.
"""

import numpy as np
import pytest

from yadism import runner

THEORY = dict(
    PTO=2,
    PTODIS=2,
    FNS="FFNS",
    NfFF=3,
    nf0=3,
    Q0=1.65,
    mc=1.51,
    mb=4.92,
    mt=172.5,
    kcThr=1.0,
    kbThr=1.0,
    ktThr=1.0,
    ZMc=False,
    ZMb=False,
    ZMt=False,
    MaxNfPdf=6,
    MP=0.938,
    HQ="POLE",
    TMC=0,
    RenScaleVar=True,
    FactScaleVar=True,
    XIR=1.0,
    XIF=1.0,
    CKM="0.97428 0.22530 0.003470 0.22520 0.97345 0.041000 0.00862 0.04030 0.999152",
    MW=80.398,
    MZ=91.1876,
    GF=1.1663787e-05,
    FONLLParts="full",
    n3lo_cf_variation=(0, 0, 0, 0),
)
XGRID = np.geomspace(1e-3, 1.0, 8)
POINTS = [dict(x=0.01, Q2=5.0), dict(x=0.1, Q2=20.0), dict(x=0.4, Q2=100.0)]
OBSERVABLES = ["F2_charm", "FL_charm", "F3_charm"]
PROJECTILES = ["neutrino", "antineutrino"]
# (alpha_s, alpha_em, log(xi_R), log(xi_F)) powers, as in the output of yadism
ORDERS = [
    (0, 0, 0, 0),
    (1, 0, 0, 0),
    (1, 0, 0, 1),
    (2, 0, 0, 0),
    (2, 0, 1, 0),
    (2, 0, 0, 1),
    (2, 0, 1, 1),
    (2, 0, 0, 2),
    (2, 0, 1, 2),
]


def toy_pdf(pids):
    """x f(x) on the x-grid, with a different normalisation for every parton."""
    shape = XGRID**0.5 * (1 - XGRID) ** 3
    return np.array([(1.0 + 0.1 * i) * shape for i in range(len(pids))])


def contracted_results(projectile, extra_theory, fns="FFNS"):
    """For each observable and point, the operator of each order contracted with the toy PDF."""
    observables = dict(
        interpolation_xgrid=XGRID,
        interpolation_polynomial_degree=4,
        interpolation_is_log=True,
        prDIS="CC",
        TargetDIS=dict(Z=1.0, A=1.0),
        ProjectileDIS=projectile,
        PolarizationDIS=0.0,
        PropagatorCorrection=0.0,
        NCPositivityCharge=None,
        observables={obs: POINTS for obs in OBSERVABLES},
    )
    out = runner.Runner(
        {**THEORY, "FNS": fns, **extra_theory}, observables
    ).get_result()
    pdf = toy_pdf(out["pids"])
    res = {}
    for obs in OBSERVABLES:
        for ipoint, esf in enumerate(out[obs]):
            assert sorted(esf.orders) == sorted(ORDERS)
            res[(obs, ipoint)] = [
                float(np.sum(esf.orders[order][0] * pdf)) for order in ORDERS
            ]
    return res


# (projectile, observable, index in POINTS) -> one value for each entry of ORDERS
REFERENCE = {
    ("neutrino", "F2_charm", 0): [
        0.010310749853736732,
        0.5754363048810499,
        0.15838182951373755,
        0.0,
        -5.178926743929449,
        25.29974064140661,
        -1.4254364656236378,
        5.144336750826614,
        0.0,
    ],
    ("neutrino", "F2_charm", 1): [
        0.17376710391730257,
        0.41368245224718453,
        0.477207091472125,
        0.0,
        -3.723142070224663,
        4.615262710770755,
        -4.294863823249125,
        2.4970162809107763,
        0.0,
    ],
    ("neutrino", "F2_charm", 2): [
        0.3708581728800937,
        -2.8380484256258653,
        -0.6061413740241848,
        0.0,
        25.542435830632787,
        -3.3414446493360432,
        5.455272366217663,
        -3.8477595561836617,
        0.0,
    ],
    ("neutrino", "FL_charm", 0): [
        0.0032292881610836563,
        0.13318605993952282,
        0.04960459464489128,
        0.0,
        -1.1986745394557052,
        15.408054555158303,
        -0.4464413518040214,
        1.6111869652284672,
        0.0,
    ],
    ("neutrino", "FL_charm", 1): [
        0.01778297106574214,
        0.32150969972466487,
        0.048836400611558806,
        0.0,
        -2.893587297521984,
        4.292111686357205,
        -0.4395276055040292,
        0.25553955422572855,
        0.0,
    ],
    ("neutrino", "FL_charm", 2): [
        0.008267431494336655,
        0.45922562639981807,
        -0.013512530266518578,
        0.0,
        -4.133030637598361,
        -3.2350570428230414,
        0.12161277239866726,
        -0.0857769650602062,
        0.0,
    ],
    ("neutrino", "F3_charm", 0): [
        0.0020661066302818947,
        -0.053715080376765166,
        0.10877723486884626,
        0.0,
        0.4834357233908864,
        -2.9121196435385177,
        -0.9789951138196162,
        3.5331497855981464,
        0.0,
    ],
    ("neutrino", "F3_charm", 1): [
        0.03343701577215007,
        -1.5472939259000864,
        0.42837069086056623,
        0.0,
        13.925645333100775,
        -4.2088162345001265,
        -3.8553362177450956,
        2.2414767266850477,
        0.0,
    ],
    ("neutrino", "F3_charm", 2): [
        0.07169136714983201,
        1.2956821485683905,
        -0.5926288437576663,
        0.0,
        -11.661139337115525,
        4.027242914402746,
        5.3336595938189975,
        -3.7619825911234552,
        0.0,
    ],
    ("antineutrino", "F2_charm", 0): [
        0.010617609140251335,
        0.6539887241813162,
        0.11967243356056913,
        0.0,
        -5.885898517631845,
        24.89528055116807,
        -1.0770519020451221,
        4.882744886661555,
        0.0,
    ],
    ("antineutrino", "F2_charm", 1): [
        0.1850360844413236,
        1.069285459144717,
        0.3602510297557761,
        0.0,
        -9.623569132302451,
        4.255289650118207,
        -3.2422592678019857,
        2.3106369883007463,
        0.0,
    ],
    ("antineutrino", "F2_charm", 2): [
        0.3977067020877139,
        -4.049180986961934,
        -0.41336929684483203,
        0.0,
        36.442628882657424,
        -3.368272240122468,
        3.720323671603489,
        -2.743327035340144,
        0.0,
    ],
    ("antineutrino", "FL_charm", 0): [
        0.0033253953380705035,
        0.14396410131291057,
        0.037480957096942866,
        0.0,
        -1.2956769118161953,
        15.333029326670582,
        -0.3373286138724857,
        1.529257375046636,
        0.0,
    ],
    ("antineutrino", "FL_charm", 1): [
        0.0189362155526529,
        0.375676839207644,
        0.036867355754513866,
        0.0,
        -3.381091552868796,
        4.28446580154778,
        -0.33180620179062476,
        0.23646587748818576,
        0.0,
    ],
    ("antineutrino", "FL_charm", 2): [
        0.008865957810270006,
        0.47497699209925665,
        -0.00921511939992143,
        0.0,
        -4.274792928893309,
        -2.8330424049626095,
        0.08293607459929286,
        -0.06115617772449465,
        0.0,
    ],
    ("antineutrino", "F3_charm", 0): [
        0.0008095136062649229,
        0.17943433599259764,
        -0.08219147646362626,
        0.0,
        -1.6149090239333783,
        3.173944117721418,
        0.7397232881726364,
        -3.35348751161492,
        0.0,
    ],
    ("antineutrino", "F3_charm", 1): [
        0.03186085870114612,
        1.6253756325335111,
        -0.3233836740012623,
        0.0,
        -14.628380692801594,
        4.641383999150113,
        2.91045306601136,
        -2.0741711108125607,
        0.0,
    ],
    ("antineutrino", "F3_charm", 2): [
        0.08107362948828101,
        -3.0727799885594775,
        0.40415417744491094,
        0.0,
        27.655019897035295,
        -3.483537595292007,
        -3.6373875970041967,
        2.682170857615649,
        0.0,
    ],
}

# fmt: off
REFERENCE_FFN0 = {
    ('neutrino', 'F2_charm', 0): [0.006346044349857239, 0.5211033853995215, 0.11314754785896583, 0.0, -4.689930468595692, 23.70450059567965, -1.0183279307306925, 5.197075493204952, 0.0],
    ('neutrino', 'F2_charm', 1): [0.1550616915974453, 0.7741538827870603, 0.48875228559040623, 0.0, -6.967384945083541, 5.043186520805627, -4.398770570313657, 2.8845668314149573, 0.0],
    ('neutrino', 'F2_charm', 2): [0.36808168261054486, -2.801864225057983, -0.5750783122978551, 0.0, 25.216778025521837, -4.154757519082444, 5.175704810680694, -3.7525582357750165, 0.0],
    ('neutrino', 'FL_charm', 0): [0.0, 0.07171370324297222, 0.0, 0.0, -0.6454233291867498, 19.488232196781503, 0.0, 0.0, 0.0],
    ('neutrino', 'FL_charm', 1): [0.0, 0.804274297465415, 0.0, 0.0, -7.238468677188735, 8.039574347278199, 0.0, 0.0, 0.0],
    ('neutrino', 'FL_charm', 2): [0.0, 0.7655507253375211, 0.0, 0.0, -6.88995652803769, -3.8483793445054086, 0.0, 0.0, 0.0],
    ('neutrino', 'F3_charm', 0): [0.0013306892874860587, -0.005898274832921449, 0.11314754785896583, 0.0, 0.05308447349629308, 6.384830122739997, -1.0183279307306925, 5.197075493204952, 0.0],
    ('neutrino', 'F3_charm', 1): [0.03251457451803488, -1.4833509013838329, 0.48875228559040623, 0.0, 13.350158112454498, -3.6318801537380776, -4.398770570313657, 2.8845668314149573, 0.0],
    ('neutrino', 'F3_charm', 2): [0.07718230837461987, 1.0543261255632503, -0.5750783122978551, 0.0, -9.488935130069251, 3.9941968731857243, 5.175704810680694, -3.7525582357750165, 0.0],
    ('antineutrino', 'F2_charm', 0): [0.006771038120959695, 0.5720422665693932, 0.08580990949497198, 0.0, -5.148380399124537, 23.189234396337987, -0.7722891854547479, 4.996276377024803, 0.0],
    ('antineutrino', 'F2_charm', 1): [0.16544615307178195, 1.3694589656675107, 0.36778767100225374, 0.0, -12.325130691007601, 4.847972558394121, -3.3100890390202835, 2.6317891996257403, 0.0],
    ('antineutrino', 'F2_charm', 2): [0.39273206539110506, -3.9147894300773904, -0.3909472683243748, 0.0, 35.233104870696515, -4.025953491128738, 3.518525414919373, -2.66385549455655, 0.0],
    ('antineutrino', 'FL_charm', 0): [0.0, 0.07504983954609068, 0.0, 0.0, -0.6754485559148161, 19.36711435540249, 0.0, 0.0, 0.0],
    ('antineutrino', 'FL_charm', 1): [0.0, 0.8457914718515528, 0.0, 0.0, -7.612123246663974, 7.889692086426126, 0.0, 0.0, 0.0],
    ('antineutrino', 'FL_charm', 2): [0.0, 0.8096396454665552, 0.0, 0.0, -7.286756809198996, -3.295533089918907, 0.0, 0.0, 0.0],
    ('antineutrino', 'F3_charm', 0): [0.0013306892874860592, 0.13003755813593182, -0.08580990949497198, 0.0, -1.170338023223386, -6.069401598636356, 0.7722891854547479, -4.996276377024803, 0.0],
    ('antineutrino', 'F3_charm', 1): [0.032514574518034904, 1.5109512500728777, -0.36778767100225374, 0.0, -13.598561250655898, 3.752588370982332, 3.3100890390202835, -2.6317891996257403, 0.0],
    ('antineutrino', 'F3_charm', 2): [0.07718230837461988, -2.9055450913233387, 0.3909472683243748, 0.0, 26.149905821910046, -3.4544374598087475, -3.518525414919373, 2.66385549455655, 0.0],
}
# fmt: on

# the two codes add the same terms in a different order, so on one machine they differ by rounding
# only (2e-15 on macOS); the numerical integrations differ between platforms (2e-10 between this
# reference, computed on macOS, and Linux), and any change of the physics is far larger than RTOL
RTOL = 1e-8
ATOL = 1e-14


@pytest.mark.parametrize("fns", ["FFNS", "FFN0"])
@pytest.mark.parametrize("extra_theory", [{}, {"CC_NNLO_massive_CGL": 0}])
@pytest.mark.parametrize("projectile", PROJECTILES)
def test_key_off_reproduces_master(projectile, extra_theory, fns):
    reference = REFERENCE if fns == "FFNS" else REFERENCE_FFN0
    res = contracted_results(projectile, extra_theory, fns)
    for (obs, ipoint), values in res.items():
        ref = reference[(projectile, obs, ipoint)]
        np.testing.assert_allclose(
            values,
            ref,
            rtol=RTOL,
            atol=ATOL,
            err_msg=f"{fns} {projectile} {obs} {ipoint}",
        )


if __name__ == "__main__":
    for fns, name in (("FFNS", "REFERENCE"), ("FFN0", "REFERENCE_FFN0")):
        print(f"{name} = {{")
        for projectile in PROJECTILES:
            for (obs, ipoint), values in contracted_results(
                projectile, {}, fns
            ).items():
                print(f'    ("{projectile}", "{obs}", {ipoint}): [')
                for v in values:
                    print(f"        {v!r},")
                print("    ],")
        print("}")
