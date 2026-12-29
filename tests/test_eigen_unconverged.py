"""eigen() must not return undefined values for modes that ARPACK did not find.

Identical columns that are not connected have the same modes. ARPACK may then stop
before it has found as many as requested, which has to be an error.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


def _build_columns(columns, elements):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.geomTransf("Linear", 1, 1.0, 0.0, 0.0)
    for column in range(1, columns + 1):
        base = 100 * column
        ops.node(base, 5.0 * column, 0.0, 0.0)
        ops.fix(base, 1, 1, 1, 1, 1, 1)
        for tag in range(base + 1, base + elements + 1):
            ops.node(tag, 5.0 * column, 0.0, 3.0 * (tag - base) / elements)
            ops.mass(tag, 1.0, 1.0, 1.0, 1.0e-3, 1.0e-3, 1.0e-3)
            ops.element("elasticBeamColumn", tag, tag - 1, tag, 0.01, 2.0e8, 8.0e7, 1.0e-5, 1.0e-5, 1.0e-5, 1)
    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-8, 10)
    ops.algorithm("Linear")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")


@pytest.mark.parametrize(
    "elements, modes",
    [
        (3, 2),  # may stop with "Maximum number of iteration reached"
        (1, 12),  # may stop with "No Shifts could be applied"
    ],
)
def test_eigen_returns_eigenvalues_or_fails(elements, modes):
    # one column has all the eigenvalues of the model
    _build_columns(1, elements)
    exact = ops.eigen("-fullGenLapack", 6 * elements)

    # ARPACK starts from another vector in each call: it only fails in some of them
    for _ in range(20):
        _build_columns(10, elements)
        try:
            eigenvalues = ops.eigen(modes)
        except ops.OpenSeesError:
            continue
        for eigenvalue in eigenvalues:
            assert any(eigenvalue == pytest.approx(value, rel=1.0e-6) for value in exact)


def test_eigen_works_after_a_failure():
    _build_columns(10, 1)
    for _ in range(20):
        try:
            ops.eigen(12)
        except ops.OpenSeesError:
            pass
        first = ops.eigen(1)[0]
        # stiffness 3EI/L^3 of a cantilever, mass 1 (and a small rotational mass)
        assert first == pytest.approx(3.0 * 2.0e8 * 1.0e-5 / 3.0**3, rel=1.0e-3)
