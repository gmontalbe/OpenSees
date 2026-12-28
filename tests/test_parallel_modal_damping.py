"""Model split over several processes with ``ops.partition()``: eigenvalues, modal damping, loads and masses
have to be the same as in a serial analysis.

It needs OpenSeesPyMP, renamed to ``opensees.so``, in this folder or in the one given by the environment
variable ``OPENSEESPYMP_PATH``, and the ``mpiexec`` of the same MPI library (``MPIEXEC`` to choose another one).
The tests are skipped otherwise. Each of them runs this file in several processes, see ``main``.
"""

import json
import os
import shutil
import subprocess
import sys

import pytest

NX, NY, NZ = 3, 2, 2  # bays and storeys
LX, LY, LZ = 5.0, 4.0, 3.0
MODES = 8
XI = 0.05
DT = 0.02
TIMEOUT = 120  # a process that waits for another one would never end


# ---------------------------------------------------------------- the model, run in each process

def node_tag(ix, iy, iz):
    """Nodes every half bay, storeys iz = 0..NZ."""
    return 10000 * iz + 100 * iy + ix + 1


def build_model(ops):
    """Frame with shell floors. The beams are connected to the columns with an equalDOF for the translations and
    rotational springs, and carry element loads; all masses are at the nodes."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.geomTransf("Linear", 1, 0.0, 1.0, 0.0)
    ops.geomTransf("Linear", 2, 0.0, 0.0, 1.0)
    ops.uniaxialMaterial("Steel01", 1, 60.0, 2.0e4, 0.05)
    ops.uniaxialMaterial("Elastic", 2, 1.0e5)
    ops.section("ElasticMembranePlateSection", 1, 1.1e7, 0.2, 0.16, 0.0)

    for iz in range(NZ + 1):
        for iy in range(2 * NY + 1):
            for ix in range(2 * NX + 1):
                if iz == 0 and (ix % 2 or iy % 2):
                    continue
                mass = 0.5 + 0.1 * ix + 0.03 * iy  # not symmetric: no pairs of equal frequencies
                ops.node(node_tag(ix, iy, iz), ix * LX / 2, iy * LY / 2, iz * LZ,
                         "-mass", mass, mass, mass, 0.01, 0.01, 0.01)
                if iz == 0:
                    ops.fix(node_tag(ix, iy, iz), 1, 1, 1, 1, 1, 1)

    ele = 0
    for iz in range(NZ):  # columns
        for iy in range(0, 2 * NY + 1, 2):
            for ix in range(0, 2 * NX + 1, 2):
                ele += 1
                ops.element("elasticBeamColumn", ele, node_tag(ix, iy, iz), node_tag(ix, iy, iz + 1),
                            0.09, 3.0e7, 1.2e7, 1.1e-3, 6.7e-4, 6.7e-4, 1)

    beams = []
    spring_node = 900000
    ele = 1000
    for iz in range(1, NZ + 1):  # beams along x, with a spring at both ends
        for iy in range(0, 2 * NY + 1, 2):
            for bay in range(NX):
                ends = []
                for ix in (2 * bay, 2 * bay + 2):
                    spring_node += 1
                    column_node = node_tag(ix, iy, iz)
                    ops.node(spring_node, *ops.nodeCoord(column_node), "-mass", 0.1, 0.1, 0.1, 0.01, 0.01, 0.01)
                    ops.equalDOF(column_node, spring_node, 1, 2, 3)
                    ele += 1
                    ops.element("zeroLength", ele, column_node, spring_node, "-mat", 2, 1, 2, "-dir", 4, 5, 6)
                    ends.append(spring_node)
                ele += 1
                ops.element("elasticBeamColumn", ele, *ends, 0.06, 3.0e7, 1.2e7, 4.0e-4, 2.0e-4, 4.5e-4, 2)
                beams.append(ele)

    ele = 5000
    for iz in range(1, NZ + 1):  # floors
        for iy in range(2 * NY):
            for ix in range(2 * NX):
                ele += 1
                ops.element("ShellMITC4", ele, node_tag(ix, iy, iz), node_tag(ix + 1, iy, iz),
                            node_tag(ix + 1, iy + 1, iz), node_tag(ix, iy + 1, iz), 1)
    return beams


def add_loads(ops, beams):
    """Element loads on all beams, nodal loads on all nodes of the top floor."""
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", *beams, "-type", "-beamUniform", 1.5, -6.0, 0.0)
    for iy in range(2 * NY + 1):
        for ix in range(2 * NX + 1):
            ops.load(node_tag(ix, iy, NZ), 4.0, 3.0, -5.0, 0.0, 0.0, 0.0)


def define_analysis(ops, kind):
    parallel = ops.getNP() > 1
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("ParallelRCM" if parallel else "RCM")
    ops.system("Mumps" if parallel else "UmfPack")
    ops.test("NormDispIncr", 1.0e-10, 30)
    ops.algorithm("Newton")
    if kind == "Static":
        ops.integrator("LoadControl", 0.25)
    else:
        ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis(kind)


def displacements(ops):
    return {str(tag): ops.nodeDisp(tag) for tag in ops.getNodeTags()}


def start(ops):
    """Static analysis, then release of the loads: the start of a free vibration."""
    beams = build_model(ops)
    add_loads(ops, beams)
    ops.partition()
    define_analysis(ops, "Static")
    assert ops.analyze(4) == 0
    static = displacements(ops)
    ops.remove("loadPattern", 1)
    ops.setTime(0.0)
    define_analysis(ops, "Transient")
    return static


def run_damped_vibration(ops, damping="modalDamping"):
    """Modal damping, with a new eigen analysis every 5 steps as the springs yield."""
    result = {"static": start(ops), "eigenvalues": [], "history": []}
    for _ in range(4):
        result["eigenvalues"].append(ops.eigen(MODES))
        if damping:
            getattr(ops, damping)(XI)
        assert ops.analyze(5, DT) == 0
        result["history"].append(displacements(ops))
    return result


def run_undamped_vibration(ops):
    return run_damped_vibration(ops, damping=None)


def run_q_vibration(ops):
    return run_damped_vibration(ops, damping="modalDampingQ")


def run_removal(ops):
    """Remove a column, some floor with its edge node, and an equalDOF during the vibration: the number of
    equations changes."""
    result = {"static": start(ops), "eigenvalues": [ops.eigen(MODES)], "history": []}
    ops.modalDamping(XI)
    assert ops.analyze(5, DT) == 0

    # each process removes what it has
    for ele in {2, 5001, 5002} & set(ops.getEleTags()):
        ops.remove("element", ele)
    edge_node = node_tag(1, 0, 1)  # only in the two floor elements
    if edge_node in ops.getNodeTags():
        ops.remove("node", edge_node)
    spring_node = 900004  # not constrained any more
    if spring_node in ops.getNodeTags():
        ops.remove("mp", spring_node)
    for _ in range(2):
        define_analysis(ops, "Transient")
        result["eigenvalues"].append(ops.eigen(MODES))
        ops.modalDamping(XI)
        assert ops.analyze(5, DT) == 0
        result["history"].append(displacements(ops))
    return result


def run_failing_element(ops):
    """The update of one element, which only one process has, fails: all processes have to report it."""
    build_model(ops)
    ops.uniaxialMaterial("Steel01", 10, 1.0e3, 2.0e8, 1.0e-3)
    ops.section("Fiber", 10, "-GJ", 1.0e4)
    ops.patch("rect", 10, 6, 6, -0.1, -0.1, 0.1, 0.1)
    ops.beamIntegration("Lobatto", 1, 10, 5)
    tip = 999999
    ops.node(tip, 0.0, 0.0, NZ * LZ + 3.0, "-mass", 1.0, 1.0, 1.0, 0.1, 0.1, 0.1)
    ops.element("forceBeamColumn", 9999, node_tag(0, 0, NZ), tip, 1, 1, "-iter", 1, 1.0e-16)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(tip, 500.0, 500.0, 0.0, 0.0, 0.0, 0.0)
    ops.partition()
    define_analysis(ops, "Transient")
    return {"has_element": 9999 in ops.getEleTags(), "analyze": ops.analyze(5, DT)}


def run_independent_models(ops):
    """Each process has its own model and serial numberer: they must not wait for each other."""
    steps = 1 + ops.getPID()
    build_model(ops)
    define = [("constraints", "Transformation"), ("numberer", "RCM"), ("system", "UmfPack"),
              ("test", "NormDispIncr", 1.0e-10, 30), ("algorithm", "Newton"), ("integrator", "Newmark", 0.5, 0.25),
              ("analysis", "Transient")]
    for command, *args in define:
        getattr(ops, command)(*args)
    eigenvalues = []
    for _ in range(steps):
        eigenvalues.append(ops.eigen(MODES))
        ops.modalDampingQ(XI)
        assert ops.analyze(1, DT) == 0
    return {"eigenvalues": eigenvalues}


def main(scenario, folder):
    """Run one scenario in this process and write its results."""
    if os.environ.get("OPENSEESPYMP_PATH"):
        sys.path.insert(0, os.environ["OPENSEESPYMP_PATH"])
    import opensees as ops

    result = globals()["run_" + scenario](ops) if scenario != "nothing" else {}
    result["processes"] = ops.getNP()
    with open(os.path.join(folder, f"{ops.getPID()}.json"), "w") as file:
        json.dump(result, file)


# ---------------------------------------------------------------- the tests

def launch(scenario, processes, folder):
    """Results of all processes."""
    mpiexec = os.environ.get("MPIEXEC") or shutil.which("mpiexec.openmpi") or shutil.which("mpiexec")
    if mpiexec is None:
        pytest.skip("no mpiexec")
    folder = folder / f"{scenario}_{processes}"
    folder.mkdir()
    env = dict(os.environ, OMP_NUM_THREADS="1", OMPI_MCA_rmaps_base_oversubscribe="1",
               OMPI_MCA_hwloc_base_binding_policy="none")
    run = subprocess.run([mpiexec, "-n", str(processes), sys.executable, os.path.abspath(__file__), scenario,
                          str(folder)], env=env, capture_output=True, text=True, timeout=TIMEOUT)
    files = sorted(folder.glob("*.json"), key=lambda path: int(path.stem))
    if scenario == "nothing":
        return [json.loads(path.read_text()) for path in files]
    assert run.returncode == 0, run.stdout[-3000:] + run.stderr[-3000:]
    assert len(files) == processes
    return [json.loads(path.read_text()) for path in files]


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    path = tmp_path_factory.mktemp("parallel")
    results = launch("nothing", 2, path)
    if [result["processes"] for result in results] != [2, 2]:
        pytest.skip("opensees is not OpenSeesPyMP, or mpiexec is of another MPI library")
    return path


@pytest.fixture(scope="module")
def serial(folder):
    """Serial results, each scenario is run once."""
    results = {}

    def get(scenario):
        if scenario not in results:
            results[scenario] = launch(scenario, 1, folder)[0]
        return results[scenario]
    return get


def assert_same_displacements(results, reference):
    """Every node is in one process at least, and has the displacements of the serial analysis."""
    scale = max(abs(value) for disp in reference.values() for value in disp)
    seen = set()
    for result in results:
        for tag, disp in result.items():
            assert disp == pytest.approx(reference[tag], abs=1.0e-6 * scale), f"node {tag}"
            seen.add(tag)
    assert seen == set(reference)


@pytest.mark.parametrize("processes", [2, 4])
@pytest.mark.parametrize("scenario", ["damped_vibration", "removal"])
def test_same_as_serial(serial, folder, scenario, processes):
    reference = serial(scenario)
    results = launch(scenario, processes, folder)
    # the model has been split
    assert all(len(result["static"]) < len(reference["static"]) for result in results)

    assert_same_displacements([result["static"] for result in results], reference["static"])
    for result in results:
        for values, expected in zip(result["eigenvalues"], reference["eigenvalues"], strict=True):
            assert values == pytest.approx(expected, rel=1.0e-6)
    for step, expected in enumerate(reference["history"]):
        assert_same_displacements([result["history"][step] for result in results], expected)


def test_damping_has_an_effect(serial):
    """Otherwise the comparison above would say nothing about the damping."""
    def top(scenario):
        return serial(scenario)["history"][-1][str(node_tag(0, 0, NZ))][0]
    assert abs(top("damped_vibration") - top("undamped_vibration")) > 0.02 * abs(top("undamped_vibration"))
    assert top("q_vibration") == pytest.approx(top("damped_vibration"), rel=1.0e-6)


def test_failed_update_in_one_process(folder):
    results = launch("failing_element", 4, folder)
    assert sum(result["has_element"] for result in results) == 1
    assert all(result["analyze"] < 0 for result in results)


def test_independent_models(serial, folder):
    results = launch("independent_models", 3, folder)
    for rank, result in enumerate(results):
        assert len(result["eigenvalues"]) == 1 + rank
        assert result["eigenvalues"][0] == pytest.approx(serial("independent_models")["eigenvalues"][0], rel=1.0e-9)


if __name__ == "__main__":
    main(*sys.argv[1:])
