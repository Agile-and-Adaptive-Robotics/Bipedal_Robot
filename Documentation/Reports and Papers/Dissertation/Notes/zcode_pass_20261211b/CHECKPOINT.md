# CHECKPOINT, second pass of 11 December 2026 (Ben's annotations on the z29 delivery)

Working copy: Draft_ZCode_20261203\chapters\. Build of record: D:\temp\zcode_pass_20261211b\build_z38 (430 pages; outside the repo; the only build kept; holds the annotation edits and is not yet delivered).
Delivered: Dissertation\Bolen_Dissertation.pdf = build z37 as saved by Ben with six annotations (17:03), and Dissertation\Bolen_Dissertation.zip (z37).
Before-copies of every edited file: Dissertation\Archive\zcode_pass_20261211b_before\ (gitignored).
Previous deliveries: Dissertation\Archive\delivery_before_20261211_1419 (z29 PDF) and delivery_before_20261211_1424 (z29 PDF and the ZIP made at 14:19).
Patch scripts in the order they ran: Notes\zcode_pass_20261211b\scripts\. Scratch: D:\temp\zcode_pass_20261211b\ (tools, rendered pages, review_z36.json).
Per-directive check with line numbers and the flagged list: Notes\zcode_pass_20261211b\DIRECTIVE_COMPLIANCE.md.
No simulation run. No commit, push, Overleaf, or hardware port.

## Status: pass complete; annotation edits pending delivery
- [x] Investigation; Ben's rulings; edits; build; page checks; delivery (z37); review.py (0 Results openings flagged); check file.
- [x] Ben's six PDF annotations on z37 (Chapter 6) read and applied to the source; build z38 is clean and NOT delivered.
- [ ] Deliver build z38 once Ben says he has finished annotating the root PDF (deliver.py moves the annotated copy to Dissertation\Archive\delivery_before_<date>, so the annotations are preserved).
- [ ] Ben's decisions on the flagged items (see DIRECTIVE_COMPLIANCE.md), on the build folders listed for cleanup, and on the simulation proposals in the report.

## Ben's rulings in this pass (11 December)
- Model names: robot23XX, last two digits = actuators per side. robot2327 = 2019 version (one actuator on each of 27 routes per side). robot2372 = Chapter 4 version (72 BPAs per side at 27 sites in the simulated installation). The simulated CAD-derived robot model is the "AARL biped"; "AARL robot" is the physical hardware.
- Stage 4 = ground stepping with harness assistance including weaning; stage 5 = no harness. Deactivated muscles do not count toward a total.
- Weaning the harness to 35 percent of body weight is a proposal for a separate session.
- Tables are never broken across pages; rotate sideways instead. Table 6.2 uses fewer words per model.
- No route fails to produce force over the range of motion; that statement is removed. "Trapezoidal" is out of table captions.
- AnimatLab's muscle is a linear Hill model (Deng et al. 2023, after Shadmehr): Table 6.2 says so with a citation.
- Old builds: Ben asked for cleanup. Only ZCode builds that hold nothing but compiled outputs were removed; every other build folder is listed in the report for his ruling.

## Findings (verified on this machine)
1. The master's-era robot model is the Gait2392 skeleton with the robot's routes: ConnorBipedal.osim has Gait2392 bodies, hinge joints, and segment masses, 92 Thelen muscles, no four-bar knee and no CAD links. So it is robot2327, not the robot CAD model. The folder also holds gait2327.osim.
2. The ground trial in Results 6.3.2 (44 of 54 routes) used the optimized Chapter 4 designs, so it is robot2372. The survey baseline (51 BPAs per side) is named "the survey baseline".
3. Defense deck v34a slide 57 (file slide 57; slide 54 is the cam extensor) gives 72 BPAs across 27 sites: 2 sites use 1, 6 use 2, 18 use 3, 1 uses 4.
4. Static optimization for Table D.2 is OpenSim's tool run by bsolve_ik.py; Python has the same calculation. Total fiber force from that run is not usable (no saved artifact for the numbers, so not in the dissertation).
5. "I disabled quadratus femoris, gemelli, and piriformis bilaterally" is true for the human model at load time (runner.py).
6. Pendulum transfer: dissertation 88 to 90 percent harness support; PosturalPilot record 72.46 to 73.80 percent. Not changed.

## Traps met in this pass
- The delivery script stops when Bolen_Dissertation.pdf is open (Acrobat or PDFgear hold a lock). Check the lock first (tools\wait_unlock.py); never end a viewer by image name. On 11 December the first attempt left the z29 ZIP unarchived (its contents are preserved by the before-copies and the archived PDF).
- Git Bash rewrites "/PID" into a path: end a process by number through PowerShell Stop-Process -Id.
- A cancelled build leaves pdflatex running; find it by its command line (it names the build folder) before editing chapters or deleting that folder.
