"""Tests for runtime parameter updates of DowelType (setParameter/updateParameter).

An update recomputes the quantities derived from the envelope parameters. One
of them is the ultimate displacement, which is either given by the user (Du)
or derived from the cap point and the descending stiffness. The user's choice
must survive getCopy() (every element holds a copy) and sendSelf()/recvSelf().
All tests therefore update a parameter to the value it already has, which must
not change the response.

Two parallel trusses (L = 1, A = 1, so strain = displacement and stress =
force) are used: the DowelType under test and an elastic one that keeps the
model stable on the descending branch.
"""

import json
import subprocess
import sys

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

FI, KP = 2.0, 50.0
K0, R1, F0, DC, KD = 1000.0, 0.05, 10.0, 1.0, 20.0
# the cap force is about 60, so the derived ultimate displacement is about 4
DU = 2.0


def _build_model(*du):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("DowelType", 1, FI, KP, 0.8, 0.2, 0.6, 0.9, 0.1,
                         0.01, 0.7, 1.1, 0.1,
                         "-exponential", K0, R1, F0, DC, KD, *du)
    ops.uniaxialMaterial("Elastic", 2, 1000.0)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.element("Truss", 2, 1, 2, 1.0, 2)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)


def _setup_analysis():
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 50)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 2, 1, 0.0)
    ops.analysis("Static", "-noWarnings")


def _run(du, n):
    ops.integrator("DisplacementControl", 2, 1, du)
    forces = []
    for _ in range(n):
        assert ops.analyze(1) == 0
        forces.append(ops.eleResponse(1, "axialForce")[0])
    return forces


def _touch_parameter():
    ops.parameter(1, "element", 1, "Fi")
    ops.updateParameter(1, FI)


@pytest.mark.parametrize("sign", [1.0, -1.0])
@pytest.mark.parametrize("du", [(), (DU,)], ids=["derived-Du", "given-Du"])
def test_update_to_same_value_keeps_response(sign, du):
    """Push past DU, with and without a (neutral) parameter update."""
    result = []
    for update in (False, True):
        _build_model(*du)
        _setup_analysis()
        forces = _run(sign * 0.05, 10)
        if update:
            _touch_parameter()
        forces += _run(sign * 0.05, 40)      # up to 2.5
        result.append(forces)
    ops.wipe()

    assert result[1] == pytest.approx(result[0], rel=1e-10, abs=1e-8)
    if du:
        assert abs(result[1][-1]) < 1e-6     # failed beyond the given Du
    else:
        assert abs(result[1][-1]) > 20.0     # still on the descending branch


# Run in a fresh interpreter, so that members recvSelf does not set cannot
# hold the right values by accident (see test_steeldrcv_save_restore.py).
_RESTORE_SCRIPT = r"""
import importlib, json, sys
args = json.loads(sys.argv[1])
sys.path[:0] = args["path"]
ops = importlib.import_module(args["module"])
ops.model("basic", "-ndm", 1, "-ndf", 1)
ops.database("File", args["db"])
ops.restore(1)
ops.parameter(1, "element", 1, "Fi")
ops.updateParameter(1, args["fi"])
ops.system("BandGeneral")
ops.numberer("Plain")
ops.constraints("Plain")
ops.test("NormDispIncr", 1.0e-10, 50)
ops.algorithm("Newton")
ops.integrator("DisplacementControl", 2, 1, 0.05)
ops.analysis("Static", "-noWarnings")
forces = []
for _ in range(40):
    if ops.analyze(1) != 0:
        break
    forces.append(ops.eleResponse(1, "axialForce")[0])
print("RESULT " + json.dumps(forces))
"""


def test_given_ultimate_displacement_survives_save_restore(tmp_path):
    db = str(tmp_path / "doweltype")
    try:
        _build_model(DU)
        _setup_analysis()
        _run(0.05, 10)
        ops.database("File", db)
        ops.save(1)
        expected = _run(0.05, 40)
    finally:
        ops.wipe()

    args = {"path": sys.path, "module": ops.__name__, "db": db, "fi": FI}
    proc = subprocess.run([sys.executable, "-c", _RESTORE_SCRIPT, json.dumps(args)],
                          capture_output=True, text=True, timeout=300)
    lines = [l for l in proc.stdout.splitlines() if l.startswith("RESULT ")]
    assert proc.returncode == 0 and lines, proc.stdout + proc.stderr
    assert json.loads(lines[-1][len("RESULT "):]) == pytest.approx(expected, rel=1e-10, abs=1e-8)
