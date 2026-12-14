"""Shorten the captions of the new figures so each full-page figure and caption fit the page; detail moves to the text.

    D:\\Anaconda\\python.exe -I patch_captions.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\97-AppendixF.tex")
t = P.read_bytes().decode("utf-8")


def set_caption(text, label, short, long):
    lab = text.index("\\label{%s}" % label)
    a = text.rindex("\\caption[", 0, lab)
    b = lab
    new = "\\caption[%s]{%s}\n" % (short, long)
    return text[:a] + new + text[b:]


def append(text, anchor, sentence):
    assert text.count(anchor) == 1, (text.count(anchor), anchor[:50])
    return text.replace(anchor, anchor + sentence)


t = append(t, "Figure~\\ref{fig:app_layer_deletion_traces} shows the voltages of the rhythm, pattern, and motor cells and the joint angles of the baseline and the four controls.",
           " The joint rows plot the joint coordinates of the model, with knee flexion negative, as a thin recorded line and a heavy \\qty{0.1}{\\second} moving average, because the joints oscillate beyond their limits.")
t = set_caption(t, "fig:app_layer_deletion_traces", "Cell voltages and joint angles during the layer-specific controls",
                "Cell voltages and joint angles for the four controls of Table~\\ref{tab:layer_stimulus}. Gray: baseline without current. Shaded band: duration of the current, named above each column. Solid: extensor cell. Dashed: flexor cell. \\textbf{(A)} Rhythm cells. \\textbf{(B)} Hip pattern cells. \\textbf{(C)} Knee and ankle pattern cells. \\textbf{(D)} Hip motor neurons. \\textbf{(E)} to \\textbf{(G)} Hip, knee, and ankle angles.")
t = append(t, "Figure~\\ref{fig:app_curriculum_traces} shows the leg and lumbar cells, the knee muscles, the knee angle, and the foot load of the four stage trials.",
           " In the first six rows the solid line is the extensor cell or the right cell and the dashed line the flexor cell or the left cell. The standing stage is shown from \\qtyrange{4}{8}{\\second} and the other stages from \\qtyrange{7}{11}{\\second}.")
t = set_caption(t, "fig:app_curriculum_traces", "Cell voltages, muscle activation, knee angle, and foot load in the four curriculum stages",
                "Leg and lumbar activity in the four stage trials of Table~\\ref{tab:app_curriculum_stages}. \\textbf{(A)} Right rhythm cells. \\textbf{(B)} Right knee pattern cells. \\textbf{(C)} Lumbar bending pattern cells. \\textbf{(D)} Lumbar rotation pattern cells. \\textbf{(E)} Erector spinae motor neurons. \\textbf{(F)} Internal oblique motor neurons. \\textbf{(G)} Vastus lateralis (solid) and semimembranosus (dashed) activation. \\textbf{(H)} Knee bend of both legs. \\textbf{(I)} Vertical foot force under each foot.")
t = set_caption(t, "fig:app_w2l_intervention_traces", "Rhythm, joints, forces, and travel during the W2L pathway interventions",
                "Rhythm-generator voltage, joint angles, heel forces, and travel of the W2L model for the intact trial and four interventions of Table~\\ref{tab:app_w2l_deletions}. \\textbf{(A)} Rhythm-generator voltage. \\textbf{(B)} Hip flexion. \\textbf{(C)} Knee flexion. \\textbf{(D)} Heel force, \\qtyrange{12}{18}{\\second}. \\textbf{(E)} Heel force, \\qtyrange{4}{30}{\\second}. \\textbf{(F)} Travel of the body from its position at \\qty{4.5}{\\second}. Blue solid: left leg. Orange dashed: right leg. Ticks: counted heel strikes.")
t = set_caption(t, "fig:app_cad_traces", "Rhythm, pattern, motor-neuron, knee, and load traces of the AARL biped",
                "AARL biped with the virtual pelvic harness over two strides, from the trial of Figure~\\ref{fig:app_cad_supported_traces}. \\textbf{(A)} Right rhythm cells. \\textbf{(B)} Right pattern cells. \\textbf{(C)} Gluteus maximus and iliacus motor neurons. \\textbf{(D)} Vastus medialis motor neuron and the motor neuron of the short head of the biceps femoris. \\textbf{(E)} Knee flexion. \\textbf{(F)} Foot load. Solid: extensor cell or muscle, or right leg. Dashed: flexor cell or muscle, or left leg.")
P.write_bytes(t.encode("utf-8"))
for lab in ("fig:app_layer_deletion_traces", "fig:app_curriculum_traces", "fig:app_w2l_intervention_traces", "fig:app_cad_traces"):
    i = t.index("\\label{%s}" % lab)
    a = t.rindex("\\caption[", 0, i)
    print(lab, "caption characters:", i - a)
print("patched")
