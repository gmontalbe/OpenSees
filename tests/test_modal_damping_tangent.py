"""modalDamping adds a full matrix to the tangent, which only the band, profile and full systems can store. With the
sparse ones only the damping forces are applied, as with modalDampingQ: the response has to be the same."""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

STOREYS = 6


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _free_vibration(system, damping):
    """Roof displacements of a shear building after an initial velocity, and the iterations of each step."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.uniaxialMaterial("Steel01", 1, 400.0, 2.0e4, 0.1)
    ops.node(0, 0.0)
    ops.fix(0, 1)
    for i in range(1, STOREYS + 1):
        ops.node(i, 0.0, "-mass", 10.0 + i)
        ops.element("zeroLength", i, i - 1, i, "-mat", 1, "-dir", 1)
        ops.setNodeVel(i, 1, 0.1 * i, "-commit")

    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(system)
    ops.test("NormDispIncr", 1.0e-12, 30)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    ops.eigen("-fullGenLapack", 3)
    if damping:
        getattr(ops, damping)(0.05)
    roof, iterations = [], []
    for _ in range(100):
        assert ops.analyze(1, 0.01) == 0
        roof.append(ops.nodeDisp(STOREYS, 1))
        iterations.append(ops.testIter())
    return roof, iterations


@pytest.mark.parametrize("system", ["UmfPack", "SparseGeneral", "BandGeneral", "ProfileSPD", "FullGeneral"])
def test_same_response_in_all_systems(system):
    reference, _ = _free_vibration("FullGeneral", "modalDamping")
    roof, _ = _free_vibration(system, "modalDamping")
    assert roof == pytest.approx(reference, abs=1.0e-9 * max(map(abs, reference)))

    undamped, _ = _free_vibration(system, None)
    assert max(map(abs, undamped)) > 1.02 * max(map(abs, roof))


def test_sparse_system_has_no_modal_tangent():
    """Same iterations as with modalDampingQ, and the full system, which does have the matrix, needs fewer."""
    roof, iterations = _free_vibration("UmfPack", "modalDamping")
    roof_q, iterations_q = _free_vibration("UmfPack", "modalDampingQ")
    assert roof == roof_q
    assert iterations == iterations_q
    _, iterations_full = _free_vibration("FullGeneral", "modalDamping")
    assert sum(iterations_full) < sum(iterations)
