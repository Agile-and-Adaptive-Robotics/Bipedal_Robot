"""Write the per-directive check file with line numbers taken from the current sources.

    D:\\Anaconda\\python.exe -I directive_check.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
ROOT = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation")
CH = ROOT / "Draft_ZCode_20261203"
OUT = ROOT / "Notes" / "zcode_pass_20261212" / "DIRECTIVE_CHECK_20261212.md"
CODE = Path(r"D:\GitHub\Bipedal_Robot\Code\Matlab\SNS_Simscape\demos")
ITEMS = [
    ("1. Apply the 50 annotations of the old Appendix D (now Appendix E.1)", [
        ("chapters/96-AppendixE.tex", "\\subsection{Coordinate Frame and Joint Directions}", "annotation 4 and 5: frames come first; numbered heading"),
        ("chapters/96-AppendixE.tex", "\\subsection{Muscle Values in the Converted Human Model}", "annotation 6: which muscles, why"),
        ("chapters/96-AppendixE.tex", "\\subsection{Moving Path Points at the Knee}", "annotation 12: wrapping, via, and moving points explained"),
        ("chapters/96-AppendixE.tex", "\\label{tab:knee_moment_arms}", "annotation 14: measured moment arms of all quadriceps paths"),
        ("chapters/96-AppendixE.tex", "\\subsection{Contact Settings}", "annotations 7 and 10"),
        ("chapters/96-AppendixE.tex", "\\subsection{Damping in the Mechanical Restraints}", "annotations 8 and 9: which joints, what the restraints are"),
        ("chapters/96-AppendixE.tex", "\\subsection{Matched-Pose Force Comparison}", "annotations 15 to 21"),
        ("chapters/96-AppendixE.tex", "\\label{tab:tendon_transients}", "annotation 22: errors with their size against the force range"),
        ("chapters/96-AppendixE.tex", "Force Commanded and Force Delivered}\\label", "annotation 27: order switched"),
        ("chapters/96-AppendixE.tex", "\\label{tab:tendon_timing}", "annotation 28: cost as a table"),
        ("chapters/96-AppendixE.tex", "\\label{tab:damping_comparison}", "result moved from prose into a table"),
        ("chapters/95-AppendixD.tex", "the motor neurons use the lower threshold listed in the table", "annotation on the caption: 'noted below' removed"),
    ]),
    ("2. Tabulate results that are written in prose", [
        ("chapters/97-AppendixF.tex", "\\label{tab:app_fsa_pool_step}", "step response of the worked pathway"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_fsa_solutions}", "solved conductances for three controllers"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_fsa_checks}", "what the script verified for each design"),
    ]),
    ("3. Connectomes are missing in parts of the appendices", [
        ("chapters/95-AppendixD.tex", "\\label{fig:app_circuit_full}", "existing W2L connectome, kept in the neuron appendix"),
        ("chapters/95-AppendixD.tex", "\\label{fig:app_circuit_core}", "existing conductance plot, kept"),
    ]),
    ("4. Appendices in the order of first reference", [
        ("main.tex", "chapters/92-AppendixA", "A: muscle calculations"),
        ("main.tex", "chapters/93-AppendixB", "B: model geometry (was C)"),
        ("main.tex", "chapters/94-AppendixC", "C: SADb records (was E)"),
        ("main.tex", "chapters/95-AppendixD", "D: neuron equations (was B)"),
        ("main.tex", "chapters/96-AppendixE", "E: tools (new)"),
        ("main.tex", "chapters/97-AppendixF", "F: results (new)"),
    ]),
    ("5. Appendix B (now D): nonspiking model first, spiking model and its reductions after", [
        ("chapters/95-AppendixD.tex", "Every controller in this dissertation is a network of one-compartment neurons", "intro no longer limited to AnimatLab and Gait2392"),
        ("chapters/95-AppendixD.tex", "\\section{Nonspiking Neuron Model}", "D.1"),
        ("chapters/95-AppendixD.tex", "\\subsection{Leaky Integrate-and-Fire as a Switched RC Circuit}", "D.7.1"),
        ("chapters/95-AppendixD.tex", "\\subsection{Firing-Rate Reduction}", "D.7.2, Wilson and Cowan"),
        ("chapters/95-AppendixD.tex", "\\subsection{Transfer Functions from the Fokker--Planck Equation}", "D.7.3"),
        ("chapters/95-AppendixD.tex", "\\subsection{Phase Response Curves and Phase Reduction}", "D.7.4, Kuramoto"),
    ]),
    ("6. Appendix B (now D) covers the three sources", [
        ("chapters/95-AppendixD.tex", "\\subsection{Networks of Coupled Neurons}", "resistor-capacitor network form (Gemini items 1 to 3)"),
        ("chapters/95-AppendixD.tex", "\\section{Sensory Inputs}", "proprioceptive and load terms, foot contact and group Ib (Gemini items 4 to 10)"),
        ("chapters/95-AppendixD.tex", "\\section{Solving for a Synaptic Conductance}", "general symbolic solve (ZCode worked example)"),
        ("chapters/95-AppendixD.tex", "\\section{Bounds on the Parameter Values}", "four layers of bounds (ZCode worked example)"),
        ("chapters/95-AppendixD.tex", "\\section{Timing: Transfer Functions and Delay}", "transfer functions and Elmore delay (Gemini items 11, 13, 14; worked example)"),
        ("chapters/95-AppendixD.tex", "\\section{Stability}", "Jacobian, loop gain, two kinds of instability (worked example)"),
    ]),
    ("7. General symbolic solution in the neuron appendix; worked example after the controller is described", [
        ("chapters/95-AppendixD.tex", "\\label{eq:app_gain}", "gain form"),
        ("chapters/95-AppendixD.tex", "\\label{eq:app_biased}", "rise from a held voltage"),
        ("chapters/95-AppendixD.tex", "\\label{eq:app_pool}", "pool scale"),
        ("chapters/97-AppendixF.tex", "\\section{Conductance Calculations on Three Controllers}", "worked example, placed after the staged-calibration section"),
        ("chapters/97-AppendixF.tex", "\\section{Staged Calibration and Coupled-Model Experiments}", "the controllers and their tuning come first"),
    ]),
    ("8. Split the old Appendix D between tools and model results", [
        ("chapters/96-AppendixE.tex", "\\chapter{Appendix E: Tools for Adapting Models and Connecting Signals}", "tools"),
        ("chapters/97-AppendixF.tex", "\\chapter{Appendix F: Circuit Implementations and Coupled-Model Experiments}", "results"),
    ]),
    ("R1. Every heading is numbered", [
        ("main.tex", "\\setcounter{secnumdepth}{4}", "four numbered levels"),
        ("main.tex", "\\hypersetup{bookmarksdepth=4}", "bookmarks to the fourth level"),
        ("chapters/97-AppendixF.tex", "\\paragraph{Running the Single-Joint Trials}\\label{sec:app_run_single_joint}", "last heading given a label"),
    ]),
    ("R6. 'law' is not used (protected or named uses listed in the report)", [
        ("chapters/93-AppendixB.tex", "as a diagonal Hookean spring in the bracket frame", "'Hooke-law spring' replaced"),
        ("chapters/15-background.tex", "isometric force model", "literature wording"),
    ]),
    ("R7. Pointers are numbered", [
        ("chapters/92-AppendixA.tex", "The equations in this section follow the Thelen formulation", "Appendix A"),
        ("chapters/92-AppendixA.tex", "The pressure-dependent calculations in Section~\\ref{sec:app_bpa_force}", "Appendix A"),
        ("chapters/93-AppendixB.tex", "trial assignments are given in Tables~\\ref{tab:app_flxpin_tests}", "Appendix B"),
        ("chapters/93-AppendixB.tex", "satisfies the rotation gate of Equation~\\eqref{eq:app_rotation_gate}", "Appendix B"),
        ("chapters/93-AppendixB.tex", "with the bypass gate of Equation~\\eqref{eq:app_bypass_gate} still controlling validity", "Appendix B"),
        ("chapters/97-AppendixF.tex", "The comparisons reported here count each contact once", "Appendix F"),
        ("chapters/94-AppendixC.tex", "use Table~\\ref{tab:sadb_field_coverage} to identify the record type", "broken table reference repaired"),
        ("chapters/09-glossary.tex", "Its divisor is specified with each quantity;", "glossary"),
    ]),
    ("R9. Methods, results, and discussion kept apart", [
        ("chapters/97-AppendixF.tex", "\\subsection{Rhythm and Motion With the Spiking Controller}", "spiking results moved to the results appendix"),
        ("chapters/97-AppendixF.tex", "\\subsection{AnimatLab Conversion Variants}", "moved with their tables and figure"),
        ("chapters/95-AppendixD.tex", "\\section{Spiking-Mirror Implementation and Calibration}", "implementation and calibration stay with the neuron equations"),
    ]),
    ("R12. File and model names in the path macro (body text; captions keep the non-linking macro)", [
        ("chapters/95-AppendixD.tex", "\\path{graded_profile.py}", "example"),
        ("chapters/96-AppendixE.tex", "\\path{bsolve_ik.py}", "example"),
    ]),
    ("Word rules applied outside the protected chapter", [
        ("chapters/70-overall.tex", "absorb the load at touchdown", "'landing' replaced"),
        ("chapters/30-torque.tex", "Torque and active-force coverage averaged over the joint range", "'angular-domain' removed from a caption"),
        ("chapters/50-database.tex", "I verified the AI tools' summaries", "'checked' replaced"),
        ("chapters/10-introduction.tex", "My first neuromechanical model ran slowly, and I tuned its controller by hand", "'we' removed"),
        ("chapters/15-background.tex", "Some of what is known about the spinal control of walking", "'we know' removed"),
    ]),
    ("10. Knee and arm reflex demonstrations repaired and rerun", [
        ("reflex_dirusso_network.m", "function [mdl, J, D] = reflex_dirusso_network", "builds the 14-cell circuit through the GUI"),
        ("sns_build_biological_knee_in.m", "[mdl, ~, ~] = reflex_dirusso_network('KneeReflexDemo', 'KneeReflexHuman_Interneurons'", "knee builder"),
        ("sns_build_gui_arm_in.m", "reflex_dirusso_network(source, 'ArmReflexGUI_Interneurons', outputFolder, struct(), 'pass')", "arm builder"),
        ("run_gui_knee_trials_in.m", "assert(numel(syn) == 16);", "knee trials"),
        ("run_gui_arm_trials_in.m", "assert(numel(syn) == 16);", "arm trials"),
    ]),
    ("11. Curriculum and resetting / non-resetting deletion results moved from prose into tables (Ben, second request)", [
        ("chapters/97-AppendixF.tex", "\\label{tab:app_curriculum_stages}", "stages of the curriculum: test and result of each stage"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_torso_conductance}", "torso-support conductance trials"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_torso_constant_lift}", "constant half-weight lift at the torso"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_trunk_moments}", "tensions of the six trunk muscles"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_trunk_intervention}", "trunk recruitment on and off"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_trunk_push}", "standing response to the push"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_pelvic_support}", "stepping with support at the pelvis"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_pelvic_kinematics}", "strides of the pelvic-support trial"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_pf_phase_pulse}", "2 nA pulses at the hip-flexor pattern cell or iliacus motor neuron"),
        ("chapters/97-AppendixF.tex", "\\label{tab:app_w2l_deletions}", "W2L pathway interventions: strikes, phase, displacement"),
    ]),
    ("12. Figures with rhythm, pattern, motor-neuron, and joint activity; kinematic overlays of the models (Ben, third request)", [
        ("chapters/97-AppendixF.tex", "\\label{fig:app_layer_deletion_traces}", "reduced Deng circuit, four controls of Table F1: rhythm, hip and knee-ankle pattern cells, hip motor neurons, hip, knee, ankle"),
        ("chapters/97-AppendixF.tex", "\\label{fig:app_model_kinematic_overlay}", "BiW2Lvar+ Stage 4, W2L model, and AARL biped against the human walking stride"),
        ("chapters/97-AppendixF.tex", "\\label{fig:app_curriculum_traces}", "four stage trials: leg rhythm and knee pattern cells, lumbar bending and rotation pattern cells, lumbar motor neurons, knee muscles, knee, foot force"),
        ("chapters/97-AppendixF.tex", "\\label{fig:app_w2l_intervention_traces}", "intact and four interventions: rhythm-generator voltage, hip, knee, heel force, travel"),
        ("chapters/97-AppendixF.tex", "\\label{fig:app_cad_traces}", "AARL biped: rhythm and pattern cells, four motor neurons, knee, foot load"),
        ("chapters/97-AppendixF.tex", "Those recordings hold the rhythm-generator voltages and not the pattern-formation or motor-neuron voltages.", "limit of the W2L recordings stated in the text"),
        ("chapters/97-AppendixF.tex", "The ankle of the W2L model is drawn in gray because the sign of that coordinate was not verified.", "unverified sign disclosed in the caption"),
        ("chapters/60-sns.tex", "show the recorded traces of the two deletion experiments", "pointer from Chapter 6 to the two deletion figures"),
    ]),
]
lines = ["# Per-directive check, pass of 12 December 2026 (build z56, 466 pages, not delivered)", "",
         "Line numbers refer to the working copy Draft_ZCode_20261203 (chapters and main.tex) and, for item 10, to the demos folder.", ""]
missing = 0
for title, items in ITEMS:
    lines.append("## " + title)
    for f, key, note in items:
        p = (CODE / f) if f.endswith(".m") else (CH / f)
        text = p.read_bytes().decode("utf-8", errors="replace").splitlines()
        hits = [i + 1 for i, l in enumerate(text) if key in l]
        if not hits:
            missing += 1
        where = ", ".join(str(h) for h in hits[:6]) if hits else "NOT FOUND"
        lines.append("- `%s:%s` %s" % (f, where, note))
    lines.append("")
OUT.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
print("written", OUT, "items", sum(len(i) for _, i in ITEMS), "not found", missing)
for title, items in ITEMS:
    for f, key, note in items:
        p = (CODE / f) if f.endswith(".m") else (CH / f)
        text = p.read_bytes().decode("utf-8", errors="replace").splitlines()
        if not any(key in l for l in text):
            print("  NOT FOUND in %s: %s" % (f, key[:70]))
