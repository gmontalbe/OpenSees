"""
Guards of HankinsonSection2d.

The section changes its material's parameters at every commit, which is only
meaningful if the material's updateParameter() keeps its committed state
consistent with the new values. The section command therefore:
  * refuses to create the section if a -param name cannot be bound;
  * self-checks the material on private copies (a parameter change must take
    effect on the current branch; re-pushing unchanged values must not alter
    the history), unless -noCheck is given.

Run (after building and copying opensees.so into this directory):
    pytest -v test_hankinson_guards.py
"""

try:
    import opensees as ops
except ImportError:
    import openseespy.opensees as ops

import pytest


def _define(mat_args, param, v0, v90, *extra):
    """Define material 1 and try to create Hankinson section 1.
    Returns True if the section was created."""
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    ops.uniaxialMaterial(*mat_args)
    try:
        ops.section('HankinsonSection2d', 1, '-paramHankinson', 1,
                    '-param', param, v0, v90, *extra)
    except Exception:
        return False
    return True


ACCEPTED = [
    (('Elastic', 1, 1000.0), 'E', 1000.0, 500.0),
    (('Steel01', 1, 100.0, 1000.0, 0.01), 'Fy', 100.0, 40.0),
    (('Steel02', 1, 100.0, 1000.0, 0.01), 'Fy', 100.0, 40.0),
    (('Hardening', 1, 1000.0, 100.0, 0.0, 10.0), 'fy', 100.0, 40.0),
    (('Concrete02', 1, -30.0, -0.002, -5.0, -0.006, 0.1, 3.0, 300.0), 'fc', -30.0, -20.0),
]

# material, parameter, and the reason it must be refused
REJECTED = [
    # A: stale derived state stored in the history
    (('ElasticPPGap', 1, 1000.0, 100.0, 0.0, 0.01), 'Fy', 100.0, 40.0),
    # B: constructor-derived constants not recomputed
    (('HystereticAsym', 1, 1000.0, 10.0, 100.0, 0.0, 0.0, 0.0), 'fo', 100.0, 40.0),
    # C: updateParameter() resets the history
    (('SteelMP', 1, 100.0, 1000.0, 0.01), 'fy', 100.0, 40.0),
    (('Concrete01', 1, -30.0, -0.002, -5.0, -0.006), 'fc', -30.0, -20.0),
]


@pytest.mark.parametrize('mat,param,v0,v90', ACCEPTED, ids=[c[0][0] for c in ACCEPTED])
def test_supported_material_is_accepted(mat, param, v0, v90):
    assert _define(mat, param, v0, v90)


@pytest.mark.parametrize('mat,param,v0,v90', REJECTED, ids=[c[0][0] for c in REJECTED])
def test_unsupported_material_is_rejected(mat, param, v0, v90):
    assert not _define(mat, param, v0, v90)


def test_noCheck_skips_the_self_check():
    mat, param, v0, v90 = REJECTED[2]          # SteelMP
    assert _define(mat, param, v0, v90, '-noCheck')


def test_checkStrain_option():
    mat, param, v0, v90 = ACCEPTED[2]          # Steel02
    assert _define(mat, param, v0, v90, '-checkStrain', 0.5)
    mat, param, v0, v90 = REJECTED[2]          # SteelMP
    assert not _define(mat, param, v0, v90, '-checkStrain', 0.5)
    # invalid value
    mat, param, v0, v90 = ACCEPTED[2]
    assert not _define(mat, param, v0, v90, '-checkStrain', -1.0)


def test_unknown_parameter_name_is_rejected():
    # the self-check cannot rescue this: binding fails before it runs,
    # and -noCheck must not bypass it either
    assert not _define(('Steel02', 1, 100.0, 1000.0, 0.01), 'notAParam', 1.0, 2.0)
    assert not _define(('Steel02', 1, 100.0, 1000.0, 0.01), 'notAParam', 1.0, 2.0, '-noCheck')
