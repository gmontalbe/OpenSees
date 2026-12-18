"""
HankinsonSection2d driving Steel02 through its Fy/E parameters.

Steel02 caches its current Menegotto-Pinto branch (asymptote intersection,
initial +/-Fy/E0 bounds) in its committed history and only recomputes it at
a load reversal. Steel02::updateParameter() must therefore re-derive that
branch, otherwise the Hankinson-interpolated parameters pushed in at every
commit have no effect on monotonic loading: a pure 90-degree push would
follow the 0-degree curve.

Run (after building and copying opensees.so into this directory):
    pytest -v test_hankinson_steel02.py
"""

try:
    import opensees as ops
except ImportError:
    import openseespy.opensees as ops

from math import isclose


FY0, FY90 = 100.0, 40.0
E0, E90 = 1000.0, 500.0
B = 0.01


def _rig(ang_dof):
    """Node 1 fixed, node 2 free in-plane, Hankinson/Steel02 zeroLengthSection,
    displacement control along global DOF ang_dof (1 = 0 deg, 2 = 90 deg)."""
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    ops.node(1, 0, 0)
    ops.fix(1, 1, 1, 1)
    ops.node(2, 0, 0)
    ops.fix(2, 0, 0, 1)
    ops.uniaxialMaterial('Steel02', 1, FY0, E0, B)
    ops.section('HankinsonSection2d', 1, '-paramHankinson', 1,
                '-param', 'Fy', FY0, FY90, '-param', 'E', E0, E90)
    ops.element('zeroLengthSection', 1, 1, 2, 1, '-orient', 1, 0, 0)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(2, 1.0 if ang_dof == 1 else 0.0, 1.0 if ang_dof == 2 else 0.0, 0.0)
    ops.system('BandGeneral')
    ops.numberer('Plain')
    ops.constraints('Plain')
    ops.test('NormDispIncr', 1e-12, 50)
    ops.algorithm('Newton')


def _drive(ang_dof, path):
    """Follow the displacement path along ang_dof; return [(disp, force)]."""
    out = []
    u = 0.0
    for target in path:
        du = target - u
        ops.integrator('DisplacementControl', 2, ang_dof, du)
        ops.analysis('Static', '-noWarnings')
        assert ops.analyze(1) == 0, "analyze failed going to %g" % target
        u = target
        f = ops.eleResponse(1, 'basicForce')
        out.append((u, f[ang_dof - 1]))
    return out


def _standalone(fy, e, path):
    """Stress of a standalone Steel02(fy, e, B) along the same strain path."""
    ops.wipe()
    ops.uniaxialMaterial('Steel02', 99, fy, e, B)
    ops.testUniaxialMaterial(99)
    out = []
    for eps in path:
        ops.setStrain(eps)
        out.append(ops.getStress())
    return out


def _linspace(a, b, n):
    return [a + (b - a) * (i + 1) / n for i in range(n)]


def _compare(ang_dof, fy, e, path, skip=1, rel_tol=1e-6, abs_tol=1e-8):
    _rig(ang_dof)
    got = _drive(ang_dof, path)
    ref = _standalone(fy, e, path)
    # The first step is evaluated with the lagged (0-deg) parameters; from
    # the first commit on, the section must follow the calibrated law.
    for i in range(skip, len(path)):
        assert isclose(got[i][1], ref[i], rel_tol=rel_tol, abs_tol=abs_tol), \
            "step %d, u=%g: section %g vs Steel02 %g" % (i, path[i], got[i][1], ref[i])


def test_monotonic_90deg_follows_90deg_steel02():
    path = _linspace(0.0, 10.0 * FY90 / E90, 80)
    _compare(2, FY90, E90, path)
    # sanity: clearly below the 0-deg yield force (the bug gave ~Fy0)
    _rig(2)
    f_end = _drive(2, path)[-1][1]
    assert f_end < 0.5 * FY0


def test_monotonic_0deg_follows_0deg_steel02():
    path = _linspace(0.0, 10.0 * FY0 / E0, 80)
    _compare(1, FY0, E0, path, skip=0)


def test_cyclic_90deg_follows_90deg_steel02():
    epsy = FY90 / E90
    path = (_linspace(0.0, 5 * epsy, 40) + _linspace(5 * epsy, -5 * epsy, 80)
            + _linspace(-5 * epsy, 8 * epsy, 100) + _linspace(8 * epsy, -3 * epsy, 60))
    _compare(2, FY90, E90, path)


def test_steel02_updateparameter_rederives_branch():
    """Standalone check: after yielding at Fy=100, lowering Fy to 50 must act
    on the current branch immediately (same as a material created with
    Fy=50 that was loaded along the first branch)."""
    def run(update):
        ops.wipe()
        ops.model('basic', '-ndm', 1, '-ndf', 1)
        ops.node(1, 0.0)
        ops.node(2, 0.0)
        ops.fix(1, 1)
        ops.uniaxialMaterial('Steel02', 1, FY0, E0, B)
        ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
        ops.parameter(1, 'element', 1, 'material', 1, 'Fy')
        ops.timeSeries('Linear', 1)
        ops.pattern('Plain', 1, 1)
        ops.load(2, 1.0)
        ops.system('BandGeneral')
        ops.numberer('Plain')
        ops.constraints('Plain')
        ops.test('NormDispIncr', 1e-12, 50)
        ops.algorithm('Newton')
        ops.integrator('DisplacementControl', 2, 1, 0.01)
        ops.analysis('Static', '-noWarnings')
        assert ops.analyze(5) == 0        # elastic, u = 0.05 (< 0.1 = Fy0/E0)
        if update:
            ops.updateParameter(1, 50.0)
        assert ops.analyze(25) == 0       # u = 0.30
        return ops.eleResponse(1, 'material', 1, 'stress')[0]

    ref = _standalone(50.0, E0, [0.05, 0.30])[-1]
    assert isclose(run(True), ref, rel_tol=1e-6)
    assert run(False) > 90.0


def test_resync_with_initial_stress_does_not_drift():
    """Steel02 reports getStrain() = strain + sig0/E0; the section must
    re-sync at the slip it fed in, not at getStrain(), or the sig0 offset is
    applied twice at every commit."""
    sig0 = 10.0
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    ops.node(1, 0, 0)
    ops.fix(1, 1, 1, 1)
    ops.node(2, 0, 0)
    ops.fix(2, 0, 0, 1)
    ops.uniaxialMaterial('Steel02', 1, FY0, E0, B, 15.0, 0.925, 0.15,
                         0.0, 1.0, 0.0, 1.0, sig0)
    ops.section('HankinsonSection2d', 1, '-paramHankinson', 1,
                '-param', 'Fy', FY0, FY90)
    ops.element('zeroLengthSection', 1, 1, 2, 1, '-orient', 1, 0, 0)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(2, 1.0, 0.0, 0.0)
    ops.system('BandGeneral')
    ops.numberer('Plain')
    ops.constraints('Plain')
    ops.test('NormDispIncr', 1e-12, 50)
    ops.algorithm('Newton')
    # ramp at 0 deg past yield (Fy0/E0 = 0.1), then hold the displacement:
    # a doubled offset would push the material further along the plastic
    # branch at every commit and then unload it elastically.
    path = _linspace(0.0, 0.15, 15) + [0.15] * 5
    got = _drive(1, path)

    ops.wipe()
    ops.uniaxialMaterial('Steel02', 99, FY0, E0, B, 15.0, 0.925, 0.15,
                         0.0, 1.0, 0.0, 1.0, sig0)
    ops.testUniaxialMaterial(99)
    for (u, f) in got:
        ops.setStrain(u)
        assert isclose(f, ops.getStress(), rel_tol=1e-6, abs_tol=1e-8), (u, f)
