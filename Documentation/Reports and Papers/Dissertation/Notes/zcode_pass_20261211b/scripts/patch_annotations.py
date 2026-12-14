"""Edits from Ben's PDF annotations on build z37 (saved 11 December 17:03), Chapter 6.
Exact-match replacements asserted once.    D:\\Anaconda\\python.exe -I patch_annotations.py [--dry]
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
F = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\60-sns.tex")
raw = F.read_bytes()
t = raw.decode("utf-8").replace("\r\n", "\n")
log = []


def rep(old, new):
    global t
    assert t.count(old) == 1, "found %d: %r" % (t.count(old), old[:80])
    t = t.replace(old, new)
    log.append("rep  " + old[:70])


# 1. "route" only for attachment locations and muscle pathways
rep("The OpenSim route began with the Gait2392 musculoskeletal model,", "The OpenSim conversion process began with the Gait2392 musculoskeletal model,")
rep("[OpenSim and CAD routes to a coupled model]{The upper route starts from muscle paths",
    "[OpenSim and CAD sequences to a coupled model]{The upper sequence starts from muscle paths")
rep("The lower route starts from the AARL robot assembly in SOLIDWORKS.", "The lower sequence starts from the AARL robot assembly in SOLIDWORKS.")

# 2. MyoConverter, its defects, and the author's corrections, stated separately
rep(" A converted model can assemble correctly even when a muscle acts in the wrong direction or produces too little force. "
    "The preparation routine therefore rotates each hip and tests anterior knee motion in flexion and medial motion in adduction before changing an axis. "
    "The conversion reversed two hip actions and assigned eight muscles a maximum active force of only \\qty{1}{\\newton}, so I corrected the hip axes and restored the force scales from OpenSim. "
    "At the knee, I replaced a misplaced rectus femoris path point with one from the vastus medialis so the muscle followed the patella during extension. ",
    "\n\nMyoConverter's converted model still assembled and ran, but three of its results were wrong: two hip actions were reversed, eight muscles had a maximum active force of only \\qty{1}{\\newton}, "
    "and one rectus femoris path point did not follow the patella. The corrections are mine and are separate from the converter. "
    "To find such defects, each hip is rotated and anterior knee motion in flexion and medial motion in adduction are tested before an axis is changed. "
    "I then corrected the hip axes, restored the force scales from OpenSim, and replaced the misplaced rectus femoris point with the patella-tracking point of vastus medialis (Section~\\ref{sec:app_repairs}). "
    "For the robot models I also modified the converter itself, so that it skips poses where the relocated paths give no force balance and fits the remaining samples (Section~\\ref{sec:app_conversion_repairs}). ")

# reference frame stated at the start of the subsection
FRAME = ("An imported assembly must share the anatomical frame of the human benchmark for a joint rotation, force direction, or torque to have the same interpretation in both models. "
         "MuJoCo's default world frame is $z$-up, whereas the OpenSim benchmark uses the International Society of Biomechanics convention adopted here, with $x$ anterior, $y$ superior, and $z$ to the robot's right \\citep{wu_for_1995,wu_isb_2002}. ")
rep(FRAME, "")
rep("The imported CAD assembly kept the orientation of its SOLIDWORKS drawing, which did not match. I therefore aligned",
    "The imported CAD assembly kept the orientation of its SOLIDWORKS drawing, which did not match that frame. I therefore aligned")
rep("A separate routing model locates the pneumatic actuator paths on those links.\n",
    "A separate routing model locates the pneumatic actuator paths on those links.\n\n" + FRAME.rstrip(" ") +
    " How each model is brought into that frame is stated where the model is introduced.\n")

# 3. results moved out of Methods into the Discussion (Validation of Tools)
RES_START = "With MuJoCo's native equations, the active force differed from OpenSim's by 9 to 58 percent"
i = t.index(RES_START)
j = t.index("\n\n", i)
res = t[i:j]
assert "the two muscles with the largest gains in $R^2$" in res and res.endswith("(Section~\\ref{sec:muscle-models-compare}).")
t = t[:i] + t[j + 2:]
log.append("cut  force-error results paragraph from Methods (%d chars)" % len(res))
rep("For example, replacing the active-force equations on the same converted muscle paths reduced the root-mean-square difference from the OpenSim reference in all 12 muscles tested (Table~\\ref{tab:force-r2}). ",
    "For example, with MuJoCo's native equations the active force differed from OpenSim's by 9 to 58 percent of each muscle's mean force in the walk (root-mean-square error). "
    "The largest absolute error was \\qty{154.7}{\\newton} in soleus, and the largest relative error was in rectus femoris. "
    "Replacing the active-force equations on the same converted muscle paths lowered every error to between 0.2 and 10 percent in all 12 muscles tested: "
    "from \\qty{27.8}{\\newton} to \\qty{3.6}{\\newton} in rectus femoris and from \\qty{39.4}{\\newton} to \\qty{1.9}{\\newton} in the short head of biceps femoris, the two muscles with the largest gains in $R^2$. "
    "No parameter was fitted to the walking forces (Table~\\ref{tab:force-r2}). The comparison lets a researcher tell an error in muscle geometry or force calculation from a change in neural recruitment. ")

# 4. the conductance subsection opens with the chain from a reference movement
rep("A desired sensory response can determine the strength of a synapse before the controller is attached to a body. The functional subnetwork approach (FSA) starts",
    "A reference movement supplies the targets. Inverse kinematics of a recorded walk gives the joint angles through a stride, and with them the stride frequency and stride length. "
    "The joint torques follow from that motion and the measured ground forces, and static optimization gives the muscle activations, and so the assumed muscle forces, that produce those torques "
    "(Section~\\ref{sec:muscle-models-compare}). With these known, the cyclic patterns of the RG and PF layers and the MN output they should produce can be set up. "
    "The remaining unknown is the strength of each synapse that makes the network produce them. "
    "A desired sensory response can determine the strength of a synapse before the controller is attached to a body. The functional subnetwork approach (FSA) starts")

print("\n".join(log))
if "--dry" not in sys.argv:
    F.write_bytes((b"\xef\xbb\xbf" if raw.startswith(b"\xef\xbb\xbf") else b"") + (t.replace("\n", "\r\n") if b"\r\n" in raw else t).encode("utf-8"))
    print("WRITTEN")
else:
    print("dry run")
