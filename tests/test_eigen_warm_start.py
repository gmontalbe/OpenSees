"""``eigen -warmStart`` starts from the modes of the previous call. It has to give the same modes as an analysis
that starts anew, whatever has happened to the model since then.

The last tests need OpenSeesPyMP, renamed to ``opensees.so``, in this folder or in the one given by the environment
variable ``OPENSEESPYMP_PATH``, and the ``mpiexec`` of the same MPI library (``MPIEXEC`` to choose another one).
They are skipped otherwise. Each of them runs this file in several processes, see ``main``.
"""

import json
import math
import os
import shutil
import subprocess
import sys

import pytest

if __name__ == "__main__" and os.environ.get("OPENSEESPYMP_PATH"):
    sys.path.insert(0, os.environ["OPENSEESPYMP_PATH"])

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

E = 3.0e7
STOREYS = 2
WARM = ["-warmStart"]
EXACT = ["-fullGenLapack"]
TIMEOUT = 120  # a process that waits for another one would never end


# ---------------------------------------------------------------- models

def start_model(transformation="PDelta"):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.geomTransf(transformation, 1, 0.0, 1.0, 0.0)
    ops.geomTransf(transformation, 2, 0.0, 0.0, 1.0)


def add_node(tag, x, y, z, mass, rotational_mass):
    ops.node(tag, x, y, z, "-mass", *[mass] * 3, *[rotational_mass] * 3)
    if z == 0.0:
        ops.fix(tag, 1, 1, 1, 1, 1, 1)


def add_beam(tag, node_i, node_j, transf, *mass):
    ops.element("elasticBeamColumn", tag, node_i, node_j, 0.06, E, 1.2e7, 1.0e-3, 4.0e-4, 4.0e-4, transf, *mass)


def add_frame(length=5.0, rotational_mass=0.01, consistent_mass=False):
    """2 x 2 bays. With equal bays every mode of one direction has a twin in the other one."""
    def tag(ix, iy, iz):
        return 100 * iz + 10 * iy + ix + 1
    mass = ("-mass", 0.3, "-cMass") if consistent_mass else ()
    nodal = 0.0 if consistent_mass else 2.0
    for iz in range(STOREYS + 1):
        for iy in range(3):
            for ix in range(3):
                add_node(tag(ix, iy, iz), 5.0 * ix, length * iy, 3.0 * iz, nodal,
                         0.0 if consistent_mass else rotational_mass)
    ele = 0
    for iz in range(STOREYS):
        for iy in range(3):
            for ix in range(3):
                ele += 1
                add_beam(ele, tag(ix, iy, iz), tag(ix, iy, iz + 1), 1, *mass)
                if ix < 2:
                    add_beam(1000 + ele, tag(ix, iy, iz + 1), tag(ix + 1, iy, iz + 1), 2, *mass)
                if iy < 2:
                    add_beam(2000 + ele, tag(ix, iy, iz + 1), tag(ix, iy + 1, iz + 1), 2, *mass)


def add_column(number, elements=2):
    """Free-standing."""
    base = 10000 + 100 * number
    add_node(base, 20.0 + 5.0 * number, 0.0, 0.0, 0.0, 0.0)
    for tag in range(base + 1, base + elements + 1):
        add_node(tag, 20.0 + 5.0 * number, 0.0, 3.0 * (tag - base) / elements, 1.0, 0.01)
        add_beam(tag, tag - 1, tag, 1)


def define_analysis(kind="Transient"):
    parallel = ops.getNP() > 1
    if parallel:
        ops.partition()
    for tag in ops.getEleTags():
        ops.parameter(tag, "element", tag, "E")
    ops.constraints("Plain")
    ops.numberer("ParallelRCM" if parallel else "RCM")
    ops.system("Mumps" if parallel else "UmfPack")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    if kind == "Static":
        ops.integrator("LoadControl", 1.0)
    else:
        ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis(kind)


def scale_stiffness(factor):
    """``factor(tag)`` for each element."""
    for tag in ops.getEleTags():
        ops.updateParameter(tag, E * factor(tag))


# ---------------------------------------------------------------- what happens between the analyses
# Each function returns the eigenvalues of all its analyses, with these options

def run_equal_pairs(options):
    add_frame()
    define_analysis()
    results = []
    for step in range(6):
        scale_stiffness(lambda tag: 1.0 - 0.002 * step)
        results.append(ops.eigen(*options, 8))
    return results


def run_different_changes(options):
    """Every element in another way, which separates the pairs, at last with a large jump."""
    add_frame(length=4.5)
    define_analysis()
    results = []
    for step in range(7):
        size = 0.01 * step if step < 6 else 0.5
        scale_stiffness(lambda tag: 1.0 - size * (tag * 7 % 10) / 10.0)
        results.append(ops.eigen(*options, 10))
    return results


def run_same_columns(options):
    """The same modes in each of them. ARPACK often finds less of them than requested."""
    for number in range(10):
        add_column(number)
    define_analysis()
    results = []
    for step in range(5):
        scale_stiffness(lambda tag: 1.0 - 0.01 * step)
        results.append(ops.eigen(*options, 6))
    return results


def run_removal(options):
    """The number of equations changes, then only the stiffness, then an element is replaced by another one."""
    add_frame(length=4.5)
    add_column(1)
    define_analysis()
    results = [ops.eigen(*options, 8), ops.eigen(*options, 8)]
    if 10102 in ops.getEleTags():
        ops.remove("element", 10102)
    if 10102 in ops.getNodeTags():
        ops.remove("node", 10102)
    ops.domainChange()  # in all processes, also without the node
    results += [ops.eigen(*options, 8), ops.eigen(*options, 8)]
    if 5 in ops.getEleTags():
        ops.remove("element", 5)
    ops.domainChange()
    results += [ops.eigen(*options, 8), ops.eigen(*options, 8)]
    return results


def run_number_of_modes(options):
    add_frame()
    define_analysis()
    return [ops.eigen(*options, modes) for modes in (3, 9, 3, 14, 1, 8)]


def run_buckling(options):
    """The load on a column gets larger than the critical one, and smaller again: one negative eigenvalue."""
    add_frame(length=4.5)
    add_column(1)
    critical = math.pi**2 * E * 4.0e-4 / (4.0 * 3.0**2)
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, 0.5, 0.9, 1.1, 1.2, 0.8, 0.7)
    ops.pattern("Plain", 1, 1)
    ops.load(10102, 0.0, 0.0, -critical, 0.0, 0.0, 0.0)
    define_analysis("Static")
    results = []
    for _ in range(6):
        assert ops.analyze(1) == 0
        results.append(ops.eigen(*options, 5))
    return results


def run_mass_without_rotations(options):
    add_frame(rotational_mass=0.0)
    define_analysis()
    results = []
    for step in range(3):
        scale_stiffness(lambda tag: 1.0 - 0.01 * step)
        results.append(ops.eigen(*options, 8))
    return results


def run_consistent_mass(options):
    """The mass matrix is not diagonal."""
    add_frame(consistent_mass=True)
    define_analysis()
    results = []
    for step in range(3):
        scale_stiffness(lambda tag: 1.0 - 0.01 * step)
        results.append(ops.eigen(*options, 8))
    return results


def run(scenario, options):
    start_model()
    return globals()["run_" + scenario](options)


SCENARIOS = ["equal_pairs", "different_changes", "same_columns", "removal", "number_of_modes", "buckling",
             "mass_without_rotations", "consistent_mass"]


# ---------------------------------------------------------------- one process

@pytest.mark.parametrize("scenario", SCENARIOS)
def test_same_eigenvalues(scenario):
    expected = run(scenario, EXACT)
    results = run(scenario, WARM)
    assert len(results) == len(expected)
    for step, (values, reference) in enumerate(zip(results, expected)):
        assert values == pytest.approx(reference[:len(values)], rel=1.0e-7), f"analysis {step}"


def test_negative_eigenvalue_is_found():
    """Otherwise the test above would say nothing about it."""
    lowest = [values[0] for values in run("buckling", WARM)]
    assert [value < 0.0 for value in lowest] == [False, False, True, True, False, False]


def modes_of(options):
    """Mode shapes, multiplied by the root of the mass, of the last one of several analyses."""
    start_model()
    add_frame(length=4.5)
    define_analysis()
    for step in range(4):
        scale_stiffness(lambda tag: 1.0 - 0.01 * step * (tag * 7 % 10) / 10.0)
        count = len(ops.eigen(*options, 9))
    return [[math.sqrt(ops.nodeMass(node, dof)) * ops.nodeEigenvector(node, mode, dof)
             for node in ops.getNodeTags() for dof in range(1, 7)] for mode in range(1, count + 1)]


def test_mode_shapes():
    """Normalised with the mass, orthogonal to each other and the same as the ones of ARPACK."""
    modes, reference = modes_of(WARM), modes_of([])
    for i, mode in enumerate(modes):
        for j in range(len(modes)):
            product = sum(a * b for a, b in zip(mode, modes[j]))
            assert product == pytest.approx(1.0 if i == j else 0.0, abs=1.0e-9)
        assert abs(sum(a * b for a, b in zip(mode, reference[i]))) == pytest.approx(1.0, abs=1.0e-6)


def test_unsymmetric_tangent():
    """The tangent of large rotations is not quite symmetric. The modes have to be orthogonal in spite of that, and
    must not depend on the previous ones."""
    def last_modes(new_start):
        start_model("Corotational")
        add_frame(length=4.5)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for node in (201, 212, 223):
            ops.load(node, 1500.0, 700.0, -300.0, 0.0, 0.0, 200.0)
        define_analysis("Static")
        for _ in range(4):
            assert ops.analyze(1) == 0
            if new_start:
                ops.domainChange()
            values = ops.eigen("-warmStart", 8)
        assert max(abs(ops.nodeDisp(201, dof)) for dof in (1, 2, 3)) > 0.3
        return values, [[math.sqrt(ops.nodeMass(node, dof)) * ops.nodeEigenvector(node, mode, dof)
                         for node in ops.getNodeTags() for dof in range(1, 7)] for mode in range(1, 9)]
    values, modes = last_modes(False)
    reference, reference_modes = last_modes(True)
    assert values == pytest.approx(reference, rel=1.0e-6)
    # it reports the high complex ones, which an unsymmetric matrix can have, as large negative ones
    exact = [value for value in ops.eigen("-fullGenLapack", 16) if value > 0.0]
    assert values == pytest.approx(exact[:8], rel=1.0e-3)
    for i in range(8):
        for j in range(8):
            product = sum(a * b for a, b in zip(modes[i], modes[j]))
            assert product == pytest.approx(1.0 if i == j else 0.0, abs=1.0e-9)
        assert abs(sum(a * b for a, b in zip(modes[i], reference_modes[i]))) == pytest.approx(1.0, abs=1.0e-5)


def test_mode_of_a_separate_part():
    """The modes of a part without connection to the rest are orthogonal to the previous modes. It gets softer, and
    has some of the lowest modes then. This may be noticed late, but has to be noticed."""
    def last_eigenvalues(options, repetitions):
        start_model()
        add_frame(length=4.5)
        add_column(1)
        define_analysis()
        scale_stiffness(lambda tag: 50.0 if tag > 10000 else 1.0)
        before = ops.eigen(*options, 6)
        before = ops.eigen(*options, 6)
        scale_stiffness(lambda tag: 1.0e-2 if tag > 10000 else 1.0)
        for _ in range(repetitions):
            after = ops.eigen(*options, 6)
        return before, after
    before, after = last_eigenvalues(WARM, 4)
    expected_before, expected_after = last_eigenvalues(EXACT, 1)
    assert expected_after[0] < 0.5 * expected_before[0]
    assert before == pytest.approx(expected_before[:6], rel=1.0e-7)
    assert after == pytest.approx(expected_after[:6], rel=1.0e-7)


@pytest.mark.parametrize("modes", [1, 2, 3])
def test_very_small_model(modes):
    """Less equations than start vectors."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.uniaxialMaterial("Elastic", 1, 100.0)
    ops.node(0, 0.0)
    ops.fix(0, 1)
    for tag in range(1, 5):
        ops.node(tag, float(tag), "-mass", 1.0)
        ops.element("truss", tag, tag - 1, tag, 1.0, 1)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Linear")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    exact = [400.0 * math.sin((2 * mode - 1) * math.pi / 18.0)**2 for mode in range(1, modes + 1)]
    for _ in range(3):
        assert ops.eigen("-warmStart", modes) == pytest.approx(exact, rel=1.0e-9)


def test_with_and_without_the_option():
    start_model()
    add_frame(length=4.5)
    define_analysis()
    expected = ops.eigen(8)
    for options in (WARM, [], WARM, WARM, EXACT, WARM):
        assert ops.eigen(*options, 8)[:8] == pytest.approx(expected, rel=1.0e-7)


# ---------------------------------------------------------------- model split over several processes

def launch(scenario, processes, options, folder):
    """Results of all processes."""
    mpiexec = os.environ.get("MPIEXEC") or shutil.which("mpiexec.openmpi") or shutil.which("mpiexec")
    if mpiexec is None:
        pytest.skip("no mpiexec")
    folder = folder / f"{scenario}_{processes}_{len(options)}"
    folder.mkdir()
    env = dict(os.environ, OMP_NUM_THREADS="1", OMPI_MCA_rmaps_base_oversubscribe="1",
               OMPI_MCA_hwloc_base_binding_policy="none")
    process = subprocess.run([mpiexec, "-n", str(processes), sys.executable, os.path.abspath(__file__), scenario,
                              str(folder), *options], env=env, capture_output=True, text=True, timeout=TIMEOUT)
    files = sorted(folder.glob("*.json"), key=lambda path: int(path.stem))
    if scenario != "nothing":
        assert process.returncode == 0, process.stdout[-3000:] + process.stderr[-3000:]
        assert len(files) == processes
    return [json.loads(path.read_text()) for path in files]


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    path = tmp_path_factory.mktemp("parallel")
    if launch("nothing", 2, [], path) != [2, 2]:
        pytest.skip("opensees is not OpenSeesPyMP, or mpiexec is of another MPI library")
    return path


@pytest.mark.parametrize("processes", [1, 2, 4])
@pytest.mark.parametrize("scenario", SCENARIOS)
def test_several_processes(folder, scenario, processes):
    expected = run(scenario, EXACT)
    for result in launch(scenario, processes, WARM, folder):
        assert len(result) == len(expected)
        for step, (values, reference) in enumerate(zip(result, expected)):
            assert values == pytest.approx(reference[:len(values)], rel=1.0e-7), f"analysis {step}"


def main(scenario, folder, *options):
    """Run one scenario in this process and write its results."""
    result = ops.getNP() if scenario == "nothing" else run(scenario, options)
    with open(os.path.join(folder, f"{ops.getPID()}.json"), "w") as file:
        json.dump(result, file)


if __name__ == "__main__":
    main(*sys.argv[1:])
