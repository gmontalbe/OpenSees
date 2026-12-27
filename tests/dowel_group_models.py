"""Hand-built dowel-group models shared by test_hankinson_dowel_group.py and
test_bolt_group_section2d.py (not a test file itself).

One zeroLengthSection element (HankinsonSection2d) per dowel, all tied to a
shared master node with rigidLink('beam', ...). Units: kN, m.
"""

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

# 0-degree (parallel-to-grain) / 90-degree (perpendicular-to-grain)
# calibration: the Foschi envelope values from Schweigler et al.
F0_0, K0_0, K1_0 = 19.1, 24460.0, 462.0
F0_90, K0_90, K1_90 = 14.18, 19640.0, 739.0

# 3x3 group geometry (Schweigler et al.): spacing parallel to grain a1,
# perpendicular a2, edge distances a3/a4
A1, A2, A3, A4 = 0.070, 0.030, 0.080, 0.030
N_ROWS, N_COLUMNS = 3, 3

DOWEL_MAT, SEC_TAG, MASTER_NODE = 20, 1, 9000


def dowel_coordinates_rp(n_rows, n_columns, a1, a2, a3, a4):
    """Grid of dowel (x, y) coordinates referred to the group's geometric
    centre (the connection's reference point RP). x runs parallel to grain
    at spacing a1 (column pitch), y runs perpendicular to grain at spacing
    a2 (row pitch); a3/a4 are the edge distances of the first row/column."""
    coords = []
    for row in range(n_rows):
        for col in range(n_columns):
            coords.append((a3 + a1 * col, a4 + a2 * row))
    x_cg = a3 + (0.5 * n_columns - 0.5) * a1
    y_cg = a4 + (0.5 * n_rows - 0.5) * a2
    return [(x - x_cg, y - y_cg) for x, y in coords]


def saws_dowel_type(tag, F0, K0, K1, DU=0.05, FI_frac=0.10,
                    R2=-0.05, R3=1.0, R4=0.0, ALPHA=0.8, BETA=1.05):
    """SAWSMaterial with the Foschi backbone
        F = (F0 + K1*|d|)(1 - exp(-K0*|d|/F0)).
    DU and R2/R3/R4/ALPHA/BETA are representative CUREE-model values, not
    fit to test data."""
    ops.uniaxialMaterial('SAWS', tag, F0, FI_frac * F0, DU, K0,
                         K1 / K0, R2, R3, R4, ALPHA, BETA)


def _hankinson_dowel_section():
    saws_dowel_type(DOWEL_MAT, F0_0, K0_0, K1_0)
    ops.section('HankinsonSection2d', SEC_TAG, '-paramHankinson', DOWEL_MAT,
                '-param', 'F0', F0_0, F0_90,
                '-param', 'S0', K0_0, K0_90,
                '-param', 'K1', K1_0, K1_90)


def build_dowel_group(dowel_coords, sec_tag, master_node, ndm=2):
    """Place one zeroLengthSection element (hosting section `sec_tag`) at
    each (x, y), and rigid-link its free node to `master_node`. The grain
    direction is global X for every dowel. Returns [(ele_tag, x, y), ...]
    in the order of dowel_coords."""
    z = [0.0] * (ndm - 2)
    fixity = [1] * (3 if ndm == 2 else 6)
    orient = [1, 0, 0] if ndm == 2 else [1, 0, 0, 0, 1, 0]

    ops.node(master_node, 0.0, 0.0, *z)
    info = []
    for i, (x, y) in enumerate(dowel_coords):
        gnode, fnode, etag = 1000 + i, 2000 + i, 1 + i
        ops.node(gnode, x, y, *z)
        ops.fix(gnode, *fixity)
        ops.node(fnode, x, y, *z)
        ops.element('zeroLengthSection', etag, gnode, fnode, sec_tag,
                    '-orient', *orient)
        ops.rigidLink('beam', master_node, fnode)
        info.append((etag, x, y))
    return info


def build_model():
    """The 3x3 group in a 2D model (ndf = 3)."""
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    _hankinson_dowel_section()
    coords = dowel_coordinates_rp(N_ROWS, N_COLUMNS, A1, A2, A3, A4)
    return build_dowel_group(coords, SEC_TAG, MASTER_NODE)


def build_model_3d():
    """The 3x3 group in a 3D model (ndf = 6), connection plane = global X-Y.
    Nothing in the model resists Uz, Rx and Ry, so they are fixed at the
    master node."""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    _hankinson_dowel_section()
    coords = dowel_coordinates_rp(N_ROWS, N_COLUMNS, A1, A2, A3, A4)
    dowels = build_dowel_group(coords, SEC_TAG, MASTER_NODE, ndm=3)
    ops.fix(MASTER_NODE, 0, 0, 1, 1, 1, 0)
    return dowels


def _load_control(load, n_steps, pattern_tag, handler):
    """Apply `load` at the master node in n_steps; return the master node's
    displacement vector after every step."""
    ops.timeSeries('Linear', pattern_tag)
    ops.pattern('Plain', pattern_tag, pattern_tag)
    ops.load(MASTER_NODE, *load)
    # without wipeAnalysis() the settings of an earlier analysis are kept
    ops.wipeAnalysis()
    ops.constraints(handler)
    ops.numberer('RCM')
    ops.system('UmfPack')
    ops.test('NormDispIncr', 1.0e-8, 25)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 1.0 / n_steps)
    ops.analysis('Static')

    disp = []
    for _ in range(n_steps):
        assert ops.analyze(1) == 0, "analysis failed to converge"
        disp.append(ops.nodeDisp(MASTER_NODE))
    return disp


def apply_normal_force(n_target, pattern_tag=5, n_steps=10):
    """Ramp the axial force N (along the grain) in the 2D model and hold it."""
    _load_control((n_target, 0.0, 0.0), n_steps, pattern_tag, 'Transformation')
    ops.loadConst('-time', 0.0)


def push_moment(m_target, n_steps, pattern_tag=1):
    """Moment pushover of the 2D model; returns (moments, rotations)."""
    disp = _load_control((0.0, 0.0, m_target), n_steps, pattern_tag,
                         'Transformation')
    m_hist = [m_target * i / n_steps for i in range(n_steps + 1)]
    return m_hist, [0.0] + [u[2] for u in disp]


def push_moment_3d(m_target, n_steps, pattern_tag=1):
    """Moment pushover of the 3D model; returns (moments, rotations).

    Uses 'Lagrange': with 'Transformation' the master node, which is partly
    fixed and also retained by every rigidLink, reports a wrong displacement
    after several load steps."""
    disp = _load_control((0.0, 0.0, 0.0, 0.0, 0.0, m_target), n_steps,
                         pattern_tag, 'Lagrange')
    m_hist = [m_target * i / n_steps for i in range(n_steps + 1)]
    return m_hist, [0.0] + [u[5] for u in disp]
