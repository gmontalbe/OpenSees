"""
Steel02::updateParameter() during an analysis.

Steel02 caches its current Menegotto-Pinto branch (asymptote intersection,
initial +/-Fy/E0 bounds) in its committed history and only recomputes it at
a load reversal. updateParameter() must therefore re-derive that branch,
otherwise a new Fy/E0/b has no effect until the next reversal.

Run (after building and copying opensees.so into this directory):
    pytest -v test_steel02_update_parameter.py
"""

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

from math import isclose


FY0 = 100.0
E0 = 1000.0
B = 0.01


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
