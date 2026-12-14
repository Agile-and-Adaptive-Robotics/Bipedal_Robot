"""Install five figures with alt text, copy their generators into the notes folder, and patch the chapter.

    D:\\Anaconda\\python.exe -I install_figs.py
"""
import hashlib
import shutil
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
DISS = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation")
CH = DISS / "Draft_ZCode_20261203" / "chapters" / "97-AppendixF.tex"
FIG = DISS / "Figures" / "97-AppendixF"
NOTES = DISS / "Notes" / "zcode_pass_20261212"
W = Path(r"D:\temp\zcode_pass_20261212\figwork")
T = Path(r"D:\temp\zcode_pass_20261212\tools")
BEFORE = Path(r"D:\temp\zcode_pass_20261212\before_z49")
BEFORE.mkdir(parents=True, exist_ok=True)
if not (BEFORE / CH.name).exists():
    shutil.copy2(CH, BEFORE / CH.name)
    print("before-copy saved")

ALT = {
    "app_layer_deletion_traces": (
        "Four columns show the four current controls of the reduced fourteen-cell circuit, from left to right: current into a hip "
        "extensor pattern cell for 1.0 second, into an extensor rhythm cell for 3.876 seconds, into a hip extensor pattern cell for "
        "3.876 seconds, and inhibiting current into a hip-flexor motor neuron for 3.876 seconds. Gray traces repeat the baseline "
        "without current. Seven rows run from 8 to 17 seconds: A rhythm cells, B hip pattern cells, C knee and ankle pattern cells, "
        "D hip motor neurons, E to G hip, knee, and ankle angles. In the neural rows the solid line is the extensor cell and the "
        "dashed line the flexor cell, and a shaded band marks the current. In the first column the stimulated pattern cell is driven "
        "upward, its flexor partner and the flexor motor neuron fall silent, the rhythm cells keep their timing, and the motor bursts "
        "return shifted. In the second column the stimulated rhythm cell is driven upward, every rhythm, pattern, and motor burst "
        "stops for the rest of the current, and the bursts return with a shifted timing. In the third column the silencing of the hip "
        "pattern pair lasts the whole current while the rhythm cells and the knee and ankle pattern cells keep time, and the bursts "
        "return on schedule. In the fourth column the flexor motor neuron is held below its resting voltage and every other cell is "
        "unchanged. The joint angles oscillate by tens of degrees beyond the limits of the model and differ little between columns. "
        "The heavy line is their 0.1 second average."),
    "app_w2l_intervention_traces": (
        "Five columns show the W2L model stepping with the pelvic harness: intact, group Ib inputs removed, all tested sensory inputs "
        "removed, Renshaw pathway removed, and commissural pathway removed. A to D show 12 to 18 seconds. E and F show 4 to 30 "
        "seconds. Blue solid lines are the left leg and orange dashed lines the right leg. A: rhythm-generator extensor voltage. "
        "B: hip flexion. C: knee flexion. D and E: heel force, with ticks at the counted heel strikes. F: forward travel of the body "
        "from its position at 4.5 seconds. In the intact and Ib-removed trials the two legs alternate and the body advances about "
        "2.2 meters. With all tested sensory inputs removed the legs keep moving and the body advances 2.0 meters, but the left and "
        "right strikes lose their even spacing. With the Renshaw pathway removed the legs keep stepping and the body advances only "
        "0.08 meter. With the commissural pathway removed only the left leg steps regularly and the body drifts backward 0.10 meter. "
        "The recordings hold no pattern-formation or motor-neuron voltages."),
    "app_curriculum_traces": (
        "Four columns show the four stages of the curriculum for the BiW2Lvar+ controller on the human model: in air without sensory "
        "input, in air with sensory input, standing, and support at the pelvis. Nine rows show 4 seconds, from 7 to 11 seconds in "
        "Stages 1, 2, and 4 and from 4 to 8 seconds in Stage 3. A: right rhythm-generator cells. B: right knee pattern cells. C: lumbar "
        "bending pattern cells. D: lumbar rotation pattern cells. E: erector spinae motor neurons. F: internal oblique motor neurons. "
        "G: activation of the vastus lateralis (solid) and semimembranosus (dashed). H: knee bend of both legs. I: vertical force under "
        "each foot. In rows A to F the solid line is the extensor cell or the right cell and the dashed line the flexor cell or the left "
        "cell. In the two air stages the leg and lumbar cells alternate and the feet carry no load. In standing the lumbar pattern "
        "cells stay at rest, the knee muscles hold a constant activation, and both feet carry load. With support at the pelvis the feet "
        "load in alternation and the lumbar motor neurons follow the step."),
    "app_model_kinematic_overlay": (
        "Three columns compare three models with a human walking stride at 0.75 meters per second, drawn as a dashed black line with "
        "its stance shaded from 0 to 60 percent of the stride. Columns: BiW2Lvar+ in Stage 4, the W2L model when intact, and the AARL "
        "biped. Rows: A hip flexion, B knee flexion, C ankle angle. Each model is the mean of its strides with a band for their range: "
        "four strides for BiW2Lvar+, sixteen for the W2L model, and six for the AARL biped. The human hip swings from 20 degrees "
        "extended to 38 flexed, and the human knee bends to 71 degrees in swing. BiW2Lvar+ starts the stride with the knee bent 62 "
        "degrees, straightens it by mid-stride, and bends it 76 degrees in swing; its hip moves from 22 degrees flexed to 16 extended. "
        "The W2L hip switches between 24 degrees extended and 17 flexed, and its knee holds about 60 degrees of flexion through swing. "
        "The AARL biped moves its hip less than 6 degrees and bends its knee between 17 and 39 degrees; its ankle stays between 31 and "
        "41 degrees. The W2L ankle is drawn in gray because the sign of that coordinate was not verified."),
    "app_cad_traces": (
        "Six rows show the AARL biped with the virtual pelvic harness from 22 to 26 seconds, about two strides. A: right "
        "rhythm-generator cells, extensor solid and flexor dashed, alternating with plateaus near 6 millivolts. B: right pattern cells, "
        "which switch between rest and about 5.5 millivolts at each change of phase. C: right gluteus maximus motor neuron (solid), "
        "which stays low, and iliacus motor neuron (dashed), which rises to about 4.5 millivolts during hip flexion. D: right vastus "
        "medialis motor neuron (solid) near 1.2 millivolts and the short head of biceps femoris motor neuron (dashed) with small "
        "bursts. E: knee flexion from 8 to 40 degrees, alternating between legs. F: vertical load under each foot, about 160 newtons "
        "under the stance foot and zero under the swing foot."),
}
for stem, text in ALT.items():
    for ext in (".pdf",):
        src, dst = W / (stem + ext), FIG / (stem + ext)
        assert not dst.exists(), "already in the Figures folder: %s" % dst
        shutil.copy2(src, dst)
        assert hashlib.sha256(src.read_bytes()).hexdigest() == hashlib.sha256(dst.read_bytes()).hexdigest()
    (FIG / (stem + ".alt.txt")).write_text(text + "\n", encoding="utf-8")
    print("installed", stem, (FIG / (stem + ".pdf")).stat().st_size, "bytes")
(NOTES / "scripts").mkdir(parents=True, exist_ok=True)
(NOTES / "figure_sources").mkdir(parents=True, exist_ok=True)
for name in ("figstyle.py", "fig_layer_deletions.py", "fig_w2l_interventions.py", "fig_curriculum_stages.py", "fig_model_overlay.py", "fig_cad_traces.py", "layer_band.py"):
    shutil.copy2(T / name, NOTES / "scripts" / name)
for p in W.glob("*_sources.json"):
    shutil.copy2(p, NOTES / "figure_sources" / p.name)
print("generators copied to", NOTES / "scripts")

raw = CH.read_bytes()
crlf = b"\r\n" in raw
t = raw.decode("utf-8").replace("\r\n", "\n")
FULL = "\\begin{figure}[p]\n\\centering\n\\includegraphics[width=\\textwidth,height=0.87\\textheight,keepaspectratio]{%s.pdf}\n\\caption[%s]{%s}\n\\label{%s}\n\\end{figure}\n"


def after_env(text, label, env):
    i = text.index("\\label{%s}" % label)
    j = text.index("\\end{%s}" % env, i) + len("\\end{%s}" % env) + 1
    return j


def insert_after_env(text, label, env, block):
    j = after_env(text, label, env)
    return text[:j] + block + text[j:]


def append_sentence(text, anchor, sentence):
    assert text.count(anchor) == 1, (text.count(anchor), anchor[:60])
    return text.replace(anchor, anchor + sentence)


# (a) layer-specific controls
t = append_sentence(t, "so these tests are interpreted through their neural responses in Table~\\ref{tab:layer_stimulus}.",
                    " Figure~\\ref{fig:app_layer_deletion_traces} shows the voltages of the rhythm, pattern, and motor cells and the joint angles of the baseline and the four controls.")
t = insert_after_env(t, "tab:layer_stimulus", "table", FULL % ("app_layer_deletion_traces", "Cell voltages and joint angles during the layer-specific controls",
    "Cell voltages and joint angles of the reduced Deng circuit and the suspended mechanical model for the four controls of Table~\\ref{tab:layer_stimulus}. Gray: baseline without current. Shaded band: duration of the current, named above each column. In the neural rows the solid line is the extensor cell of the pair and the dashed line the flexor cell. \\textbf{(A)} Rhythm-generator half-centers. \\textbf{(B)} Hip pattern-formation half-centers. \\textbf{(C)} Knee and ankle pattern-formation half-centers. \\textbf{(D)} Hip motor neurons. \\textbf{(E)} to \\textbf{(G)} Hip, knee, and ankle angles in the coordinates of the model, with knee flexion negative. In the joint rows the thin line is the recorded angle and the heavy line its \\qty{0.1}{\\second} moving average, because the joints oscillate beyond the joint limits of the model.",
    "fig:app_layer_deletion_traces"))
# (d) overlay after the test index table
t = append_sentence(t, "Table~\\ref{tab:app_controller_tests} gives the corresponding record for every model family in Table~\\ref{tab:sns_model_configurations}.",
                    " Figure~\\ref{fig:app_model_kinematic_overlay} overlays the joint angles of three of the models on a human walking stride.")
blk = "\\begin{figure}[htbp]\n\\centering\n\\includegraphics[width=\\textwidth]{app_model_kinematic_overlay.pdf}\n\\caption[%s]{%s}\n\\label{%s}\n\\end{figure}\n" % (
    "Joint angles of three models over one stride against the human walking reference",
    "Right hip, knee, and ankle angles of three coupled models over one stride, against a human walking reference at \\qty{0.75}{\\meter\\per\\second} (dashed black; shaded: human stance). Each model curve is the mean of its complete strides and the band their range: four strides for BiW2Lvar+ in Stage~4 (Table~\\ref{tab:app_curriculum_stages}), sixteen for the W2L model, and six for the AARL biped. Zero is the loading onset of the right foot. Hip flexion and ankle dorsiflexion are positive, and the knee is shown as flexion. \\textbf{(A)} Hip. \\textbf{(B)} Knee. \\textbf{(C)} Ankle. The ankle of the W2L model is drawn in gray because the sign of that coordinate was not verified.",
    "fig:app_model_kinematic_overlay")
t = insert_after_env(t, "tab:app_controller_tests", "table", blk)
# (c) curriculum stages
t = append_sentence(t, "Table~\\ref{tab:app_curriculum_stages} lists the test and the result of each stage.",
                    " Figure~\\ref{fig:app_curriculum_traces} shows the leg and lumbar cells, the knee muscles, the knee angle, and the foot load of the four stage trials.")
t = insert_after_env(t, "tab:app_curriculum_stages", "table", FULL % ("app_curriculum_traces", "Cell voltages, muscle activation, knee angle, and foot load in the four curriculum stages",
    "Leg and lumbar activity in the four stage trials of Table~\\ref{tab:app_curriculum_stages}, over \\qty{4}{\\second}. \\textbf{(A)} Right rhythm-generator cells. \\textbf{(B)} Right knee pattern-formation cells. \\textbf{(C)} Lumbar bending pattern-formation cells. \\textbf{(D)} Lumbar rotation pattern-formation cells. \\textbf{(E)} Erector spinae motor neurons. \\textbf{(F)} Internal oblique motor neurons. \\textbf{(G)} Activation of the vastus lateralis (solid) and the semimembranosus (dashed). \\textbf{(H)} Knee bend of both legs. \\textbf{(I)} Vertical foot--ground force under each foot. In rows (A) to (F) the solid line is the extensor cell or the right cell and the dashed line the flexor cell or the left cell. Stages 1, 2, and 4 are shown from \\qtyrange{7}{11}{\\second} and Stage 3 from \\qtyrange{4}{8}{\\second}. In the standing stage the walking command holds the lumbar pattern cells at rest.",
    "fig:app_curriculum_traces"))
# (b) W2L interventions
t = append_sentence(t, "Heel-strike phase, progression, and continuing joint flexion and extension distinguished interventions that a count of moving limbs alone would group together.",
                    " Figure~\\ref{fig:app_w2l_intervention_traces} shows the rhythm-generator voltage, joint angles, heel forces, and travel of the intact trial and four interventions. Those recordings hold the rhythm-generator voltages and not the pattern-formation or motor-neuron voltages.")
t = insert_after_env(t, "tab:app_w2l_deletions", "table", FULL % ("app_w2l_intervention_traces", "Rhythm, joints, forces, and travel during the W2L pathway interventions",
    "Rhythm-generator voltage, joint angles, heel forces, and travel of the W2L model with the pelvic harness for the intact trial and four interventions of Table~\\ref{tab:app_w2l_deletions}. \\textbf{(A)} Extensor rhythm-generator voltage. \\textbf{(B)} Hip flexion. \\textbf{(C)} Knee flexion. \\textbf{(D)} Heel force over \\qtyrange{12}{18}{\\second}. \\textbf{(E)} Heel force over \\qtyrange{4}{30}{\\second}. \\textbf{(F)} Travel of the body, the forward position of its center of mass from the value at \\qty{4.5}{\\second}. Blue solid: left leg. Orange dashed: right leg. Ticks mark the heel strikes counted in the table. The recordings hold the rhythm-generator voltages, joint angles, and contact forces. They do not hold pattern-formation or motor-neuron voltages.",
    "fig:app_w2l_intervention_traces"))
# (e) AARL biped traces
t = append_sentence(t, "With lateral and orientation guidance active, the model ended \\qty{74.7}{\\milli\\meter} behind its starting position.",
                    " Figure~\\ref{fig:app_cad_traces} shows the rhythm and pattern voltages, four motor neurons, the knee angles, and the foot loads over two strides.")
blk = "\\begin{figure}[htbp]\n\\centering\n\\includegraphics[width=0.7\\textwidth]{app_cad_traces.pdf}\n\\caption[%s]{%s}\n\\label{%s}\n\\end{figure}\n" % (
    "Rhythm, pattern, motor-neuron, knee, and load traces of the AARL biped",
    "AARL biped with the virtual pelvic harness over two strides, \\qtyrange{22}{26}{\\second}, from the trial of Figure~\\ref{fig:app_cad_supported_traces}. \\textbf{(A)} Right rhythm-generator cells. \\textbf{(B)} Right pattern-formation cells. \\textbf{(C)} Right gluteus maximus and iliacus motor neurons. \\textbf{(D)} Right vastus medialis motor neuron and the motor neuron of the short head of the biceps femoris. \\textbf{(E)} Knee flexion of both legs. \\textbf{(F)} Vertical load under each foot. In rows (A) to (D) the solid line drives an extensor muscle or is the extensor cell, and the dashed line drives a flexor muscle or is the flexor cell. In rows (E) and (F) the solid line is the right leg.",
    "fig:app_cad_traces")
t = insert_after_env(t, "fig:app_cad_supported_traces", "figure", blk)
CH.write_bytes((t.replace("\n", "\r\n") if crlf else t).encode("utf-8"))
print("chapter patched: line endings", "CRLF" if crlf else "LF", "; figures referenced:", t.count("fig:app_layer_deletion_traces"), t.count("fig:app_w2l_intervention_traces"), t.count("fig:app_curriculum_traces"), t.count("fig:app_model_kinematic_overlay"), t.count("fig:app_cad_traces"))
