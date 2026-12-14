r"""The static analysis of Li's walker on the corrected body (spinal\w2l_li\w2l_li.xml), not on the old port.

li_statics.py holds the analysis and loads the old port file, whose MuJoCo muscles it also measures. This wrapper
runs that same code, unchanged, with eighteen exact substitutions (each must match once, or nothing runs):
  1. the model file: w2l_li.xml instead of w2l_ground.xml;
  2. the actuator list also reads the model's <motor> elements;
  3. the muscles are found under Li's own names (the corrected model carries them) instead of the port's names;
  4. and 5. the two places that measured the force of the port's MuJoCo muscles write "not available" instead;
  6. to 9. the trunk frame. In the port the trunk body's local z axis points up; in Li's file (and the corrected model)
     its local y axis points up. "Trunk upright" is therefore a 90 degree turn about x, a trunk pitch is that turn
     followed by a turn about the world y axis, and the trunk's up axis is column 1 of its rotation matrix.
  10. the knee range of the grid: the port turned the knee axis and range around (reading -60 to 0); Li's file reads
     0 to 60 in flexion. The signs of the readings are measured from the model (SGN), so they follow by themselves.
  11. the walker project's muscle on the same attachment path is filed under the port's name; the lookup is mapped.
  12. the front leg of the feet-apart family is placed by the mean of the four lowest corners of its foot box instead of
      its lowest corner (see the note at the substitution).
  13. and 14. trunk pitch scanned to 45 degrees forward in the two-foot grid and in the one-leg family (was 12.5).
  15. stance knee readings of the one-leg family from 0 to 22.5 (the port run started at its reference posture).
  16. a small arena for both evaluation copies of the model (see the note at the substitution).
  17. the front-leg solver of the feet-apart family: more iterations and a larger step limit.
  18. the back of the sole is the back edge of the heel pad (the foot box hangs above the ground; see the note there).
The base script itself was corrected where a formula was wrong for every body: the pitch residual of that solver is now
in degrees (it was divided by 57.3 instead of multiplied), and the hip flexion and extension allowed follow the measured
sign of the joint. The port-era run (li_statics_r2) predates these corrections and is superseded.
In w2l_li.xml a joint reading is Li's angle (the builder reverses the hinge axis): knee 0 to 60 flexion, hip -15
extension to 23 flexion, ankle -20 to -5 (a reading of -12.5 puts the foot at a right angle to the shank; with a level
foot the shank can lean 7.5 degrees back to 7.5 degrees forward).
Everything else (postures, grids, demands, limits, timing) is the code of li_statics.py.

    D:\Anaconda\envs\myo\python.exe -I li_statics_w2l_li.py <output folder>
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[6]
OLD = HERE / "li_statics.py"
NEW_XML = r'XML = REPO / "Code" / "MuJoCo_SNS" / "spinal" / "w2l_li" / "w2l_li.xml"'

src = OLD.read_text(encoding="utf-8")
SUBS = [
    (r'XML = REPO / "Code" / "MuJoCo_SNS" / "spinal" / "w2l_mujoco" / "w2l_ground.xml"', NEW_XML),
    (r"""ACT_TENDON = dict(re.findall(r'<muscle name="([^"]+)" tendon="([^"]+)"', src))""",
     r"""ACT_TENDON = dict(re.findall(r'<muscle name="([^"]+)" tendon="([^"]+)"', src))
ACT_TENDON.update(dict(re.findall(r'<motor name="([^"]+)" tendon="([^"]+)"', src)))"""),
    ("for pname, lname in PORT2LI.items():",
     "for pname, lname in (PORT2LI if '<muscle ' in src else {v: v for v in PORT2LI.values()}).items():"),
    ('mu = muscles_at(d, port=True)', 'mu = dict(muscles_at(d, port=False), Tport=np.full(m.nu, np.nan))'),
    ('mp = muscles_at(ref["_d"], port=True)', 'mp = dict(muscles_at(ref["_d"], port=False), Tport=np.full(m.nu, np.nan))'),
    ("IDQ = np.array([1.0, 0.0, 0.0, 0.0])", "IDQ = np.array([math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0])   # trunk upright: local y up"),
    ("return set_pose(np.array([-p[0], 0.0, -cz]), qy(a), ang)", "return set_pose(np.array([-p[0], 0.0, -cz]), qmul(qy(a), IDQ), ang)"),
    ('"trunk_pitch": math.atan2(R[0, 2], R[2, 2]) * DEG,', '"trunk_pitch": math.atan2(R[0, 1], R[2, 1]) * DEG,'),
    ('"hip_flex": (phi(thigh) - phi(-R[:, 2])) * DEG,', '"hip_flex": (phi(thigh) - phi(-R[:, 1])) * DEG,'),
    # the knee. The port turned its axis and its range around (reading -60 to 0); Li's file reads 0 to 60 in flexion
    ("for kappa in np.arange(0.0, -kr[0] + 1e-9, 2.5):", "for kappa in np.arange(0.0, max(-kr[0], kr[1]) + 1e-9, 2.5):"),
    # 11. the walker project's muscle on the same attachment path is filed under the port's name, not Li's
    ('q = CMP["w2l"]["muscles"][mu["port"]]', 'q = CMP["w2l"]["muscles"][{v: k for k, v in PORT2LI.items()}[mu["port"]]]'),
    # 12. the height residual of the front leg in the feet-apart family. The lowest corner of the foot box has a kink at
    # level (the minimum switches between the front and the back corner), and Li's two legs are not exact mirror copies
    # (with equal joint readings the right foot sits one micrometer lower), so the solver started away from its answer and
    # walked off. The mean of the four lowest corners, taken against the same mean of the level rear foot, is smooth.
    ('corners(dd, gid("foot_R"))[:, 2].min() * 10',
     'np.sort(corners(dd, gid("foot_R"))[:, 2])[:4].mean() * 10 - np.sort(corners(d0, gid("foot_L"))[:, 2])[:4].mean() * 10'),
    # 13. and 14. trunk pitch of the two-foot grid and of the one-leg family, extended from 12.5 to 45 degrees forward. On
    # Li's body the admissible forward pitch reached the old upper edge of both grids, so that edge was not a limit.
    ("for psi in np.arange(-60.0, 12.51, 2.5):", "for psi in np.arange(-60.0, 45.01, 2.5):"),
    ("for psi in np.arange(-30.0, 12.51, 2.5):", "for psi in np.arange(-30.0, 45.01, 2.5):"),
    # 15. stance knee readings of the one-leg family, 0 to 22.5 in steps of 2.5 (the port run started at its reference, 25).
    ('for kappa in (ref["knee_flex_deg"], ref["knee_flex_deg"] + 5.0, ref["knee_flex_deg"] + 10.0, ref["knee_flex_deg"] + 15.0):',
     'for kappa in np.arange(0.0, 22.5 + 1e-9, 2.5):'),
    # 17. the front-leg solver of the feet-apart family may take 200 iterations of at most 0.2 rad (was 60 of 0.05 rad).
    ("def newton(fun, x0, tol=1e-10, iters=60, step=0.05):", "def newton(fun, x0, tol=1e-10, iters=200, step=0.2):"),
    # 18. the back of the sole is the back edge of the heel pad, not of the foot box. In Li's file the foot box hangs
    # 5.4 mm above the bottom of the heel pad and reaches 1.0 cm behind the ankle axis; with the foot down it cannot touch
    # the ground. The heel pad is the lowest part of the foot and starts 0.5 cm ahead of the ankle axis. Counting the box
    # made the sole 1.5 cm longer at the heel than anything that can carry weight. The front edge stays the union.
    ('{"x_rear": float(pts[:, 0].min()), "x_front"', '{"x_rear": float(pads[:, 0].min()), "x_front"'),
]
for old, new in SUBS:
    assert src.count(old) == 1, ("substitution does not match exactly once", old[:60], src.count(old))
    src = src.replace(old, new)
# 16. both evaluation copies of the model get a small arena (MuJoCo's scratch space). With the automatic size every copy of
# the data kept for a scanned posture reserves 14.7 MB, and the larger two-foot grid overran the memory of the machine.
# The arena holds only scratch arrays; its size changes no result.
OLD_LOAD = """from_xml_string(src.replace(GROUND, GROUND.replace('pos="0 0 0"', 'pos="0 0 -10"')))"""
NEW_LOAD = """from_xml_string(src.replace(GROUND, GROUND.replace('pos="0 0 0"', 'pos="0 0 -10"')).replace("<default>", '<size memory="131072"/><default>', 1))"""
assert src.count(OLD_LOAD) == 2, ("model loads not found twice", src.count(OLD_LOAD))
src = src.replace(OLD_LOAD, NEW_LOAD)
assert "np.full" in src and "import numpy as np" in src

if __name__ == "__main__":
    import tempfile
    # the substituted source is saved beside nothing else, so that an error names the line that actually ran
    tmp = Path(tempfile.gettempdir()) / "li_statics_as_run_on_w2l_li.py"
    tmp.write_text(src, encoding="utf-8")
    print("model of this run: w2l_li.xml (Li's file converted with every local coordinate kept); analysis code: li_statics.py")
    exec(compile(src, str(tmp), "exec"), {"__name__": "__main__", "__file__": str(OLD)})
