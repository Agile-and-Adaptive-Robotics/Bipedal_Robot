"""Chapter 7: add the "what do I do" workflow examples Ben asked for (one paragraph per kind of change).

    D:\\Anaconda\\python.exe patch_ch7_workflow.py

Inserted in the last section of Chapter 7, after the paragraph that opens with the workflow figure and before the figure.
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\70-overall.tex")
s = P.read_text(encoding="utf-8")
anchor = "A force shortfall at a known pressure points to the actuator or its route. If force is adequate but the foot accepts load late, compare when the muscle was recruited and when the joint moved.\n"
assert s.count(anchor) == 1, s.count(anchor)
paras = [
    "Each part of this dissertation supplies one step of that workflow, and the order of the steps tells a researcher where to return after a change. "
    "Chapter~\\ref{ch:muscles} gives the force of a BPA at a pressure and a length, Chapter~\\ref{ch:torque} turns that force into torque at a joint through a route, "
    "Chapter~\\ref{ch:database} supplies the sensory pathways that a controller can be built from, and Chapter~\\ref{ch:sns} connects the controller to the resulting mechanical model. "
    "Four examples follow, one for each kind of change.",

    "A change to the BPA actuator model enters at the actuator models of Section~\\ref{sec:sns_force_damping} and nowhere else. "
    "The new force equation replaces the old one in the MuJoCo actuator and in the SNS-Simscape block, while the routes, the controller, and the test stay as they were. "
    "Force is compared first at the same pressure and length during a prescribed motion, as in the force comparisons of Appendix~\\ref{sec:app_force_cost}. "
    "The stepping trial comes second, so that any change in clearance or in where the foot comes down can be attributed to the actuator model rather than to a controller that was retuned at the same time.",

    "An improved CAD model or a moved actuator attachment on the robot enters at the step that prepares the mechanical models (Section~\\ref{sec:sns_gait_comparison_main}). "
    "The revised assembly is imported into MuJoCo and into Simscape Multibody again, and the routes are attached to the new link geometry. "
    "Route length and moment arm are then checked at several joint postures against the previous model, because a moved attachment changes both. "
    "The trial with ideal tensile actuators is repeated first as a reference for the forces the linkage needs, and the pneumatic trial follows it, in the order used for the CAD robot (Section~\\ref{sec:sns_cad_methods}).",

    "A model scaled in OpenSim, or a muscle whose origin and insertion were moved in the OpenSim GUI, enters at the same step by a different route. "
    "The saved model is converted to MuJoCo with MyoConverter, and the conversion checks are repeated for the muscles that moved, because joint axes and muscle paths are what the conversion translates. "
    "Each changed muscle must still connect to its motor neuron pool and to its length, velocity, and force feedback, so that mapping is inspected before a trial is run. "
    "The controller then keeps its fitted conductances, and the trial that passed before the change is repeated to show what the new mechanics altered.",

    "Moving a neural model to a different mechanical model leaves its connection list unchanged and changes everything that connects it to the body. "
    "The circuit keeps its fitted conductances, its motor neurons are connected to the new model's actuators, and the sensory pathways are recalculated with the functional subnetwork approach so that an input from the new body produces the intended voltage response. "
    "The descending drive and the virtual harness are set next, and the curriculum of Section~\\ref{sec:sns_curriculum_main} is then repeated from the stage with the feet off the ground. "
    "Repeating it stage by stage shows whether the rhythm, its synchronization with sensory input, or the recruitment has to be refitted for the new body, which a single ground trial could not show.",
]
P.write_text(s.replace(anchor, anchor + "\n" + "\n\n".join(paras) + "\n"), encoding="utf-8")
print("Chapter 7 workflow paragraphs added:", len(paras))
