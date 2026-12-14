"""Last small edits of the 11 December pass, each an exact-match replacement asserted once:
  - robot2327 / robot2372 named in Background, Chapter 4, and Appendix C where "robot model" was meant;
  - first sentence of the SNS-Simscape subsection uses Ben's word (replicates) and drops a hedge I had no evidence for;
  - harness pointer where assistance is mentioned before the harness section;
  - remaining 'check' words in the edited files;
  - 'trapezoidal' out of the Chapter 4 sentence (the definition in Appendix C stays).

    D:\\Anaconda\\python.exe -I patch_last.py [--dry]
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
CH = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters")
dry = "--dry" in sys.argv
EDITS = {
    "15-background.tex": [
        ("for both the Gait2392 model and a PAM-actuated robot leg model, demonstrating",
         "for both the Gait2392 model and its pneumatic version, robot2327, demonstrating"),
        ("across the human and robot models \\citep{bolen_bipedal_2019}.", "across the human model and robot2327 \\citep{bolen_bipedal_2019}."),
        ("and the right column shows the robot model.", "and the right column shows robot2327."),
    ],
    "30-torque.tex": [
        ("I applied the actuator and tackle search to the robot-leg muscle routing of my master's model \\citep{bolen_determination_2019}: the expanded design chooses",
         "I applied the actuator and tackle search to the routing of robot2327 \\citep{bolen_determination_2019}: robot2372, the expanded design, chooses"),
        ("and the reported coverage is the equal-site mean of angular-domain fractions, estimated with trapezoidal area weights (Appendix~\\ref{app:model_geometry}).",
         "and the reported coverage is the mean over the 27 sites of the fraction of the evaluated joint range over which the requirement is met (Appendix~\\ref{app:model_geometry})."),
    ],
    "94-AppendixC.tex": [
        ("\\section{Master's Robot Model: Joint Coordinates and Actuator Sizes}", "\\section{Robot2327: Joint Coordinates and Actuator Sizes}"),
        ("This comparison extends the 27 actuator sites of my master's robot-leg model \\citep{bolen_determination_2019}.",
         "This comparison extends the 27 actuator sites of robot2327, my master's robot-leg model \\citep{bolen_determination_2019}."),
        ("for the 27-site comparison of my master's robot-leg model.", "for the 27-site comparison of robot2327."),
        ("The displayed envelopes and bend-radius checks explain", "The displayed envelopes and bend-radius tests explain"),
        ("A collinearity check can also remove", "A collinearity test can also remove"),
    ],
    "70-overall.tex": [
        ("by checking the torque each route delivers under load.", "by evaluating the torque each route delivers under load."),
    ],
    "95-AppendixD.tex": [
        ("SNS-Simscape reproduces the neuron and synapse models of SNS-Toolbox as Simulink blocks, as closely as the block framework allows, so that",
         "SNS-Simscape replicates the neuron and synapse models of SNS-Toolbox as Simulink blocks, so that"),
        ("Upward pelvic assistance was \\qty{70}{\\percent} of body weight.",
         "Upward assistance from the virtual harness (Section~\\ref{sec:app_harness}) was \\qty{70}{\\percent} of body weight."),
        ("Six channels on two sides give 48 channel-cycle checks.", "Six channels on two sides give 48 channel-cycle tests."),
        ("This differs from the original twelve checks on cycle-averaged channels.", "This differs from the original twelve tests on cycle-averaged channels."),
        ("Fixed native timing & 48/48 checks at the nominal", "Fixed native timing & 48/48 tests at the nominal"),
        ("require preflight checking.", "require a preflight test."),
        ("actuator-force checks against the stated equations.", "actuator-force tests against the stated equations."),
        ("Build and check the MuJoCo--Simulink runtime bridge", "Build and test the MuJoCo--Simulink runtime bridge"),
        ("& Check implemented PF transmission against declared", "& Test implemented PF transmission against declared"),
        ("after a failed PF-design check.", "after a failed PF-design test."),
        ("cadence-controlled replay checks, and live timing acceptance", "cadence-controlled replay tests, and live timing acceptance"),
        ("drawing checks do not alter circuit equations.", "drawing tests do not alter circuit equations."),
        ("scoped evaluator timing are checked separately.", "scoped evaluator timing are evaluated separately."),
    ],
}
total = 0
for name, pairs in EDITS.items():
    f = CH / name
    raw = f.read_bytes()
    text = raw.decode("utf-8").replace("\r\n", "\n")
    for old, new in pairs:
        c = text.count(old)
        assert c == 1, "%s: found %d: %r" % (name, c, old[:70])
        text = text.replace(old, new)
        total += 1
    if not dry:
        f.write_bytes((b"\xef\xbb\xbf" if raw.startswith(b"\xef\xbb\xbf") else b"") + (text.replace("\n", "\r\n") if b"\r\n" in raw else text).encode("utf-8"))
    print("%-18s %d replacements" % (name, len(pairs)))
print("total", total, "| dry run" if dry else "| WRITTEN")
