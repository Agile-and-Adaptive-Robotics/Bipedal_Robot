# Comparison of the ZCode build 16 with Codex's 11 December build

Scope: structure (every bookmarked heading), the figures Chapter 6 includes, and which results each build carries. Numbers inside the text are not compared here; that check comes with the combined chapter.

| | Codex, 11 December | ZCode, build 16 (01:41) |
| --- | --- | --- |
| File | `C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec11_Dissertation\Bolen_Dissertation.pdf` | `Draft_ZCode_20261203\build_16\main.pdf` |
| Pages | 388 | 366 |
| Chapter 6 starts | page 157 | page 159 |
| Chapter 6 length | 37 pages (157 to 193) | 38 pages (159 to 196) |

## 1. Chapters 1 to 5 and Chapter 7

Same headings in both, in the same order. Page numbers differ by one or two. Chapter 7 (Discussion) has the same five headings in both (Overview; Research Contributions and Future Work with four parts; From Design Tools to Neuromechanical Experiments).

## 2. Chapter 6: different section lists

Codex's section list matches the 11 December directives item for item. The ZCode chapter still has the tools story of 7 to 9 December and has none of the new sections.

| Directive of 11 December | Codex | ZCode build 16 |
| --- | --- | --- |
| 6.1 | The Controller-Transfer Problem | The Limits of Hand Tuning in AnimatLab |
| Methods, tools | Tools: Preparing the Mechanical Models; Calculating Synaptic Conductances; Controller Fitting and Optimization; SNS-Simscape; Sparse Neural Update | Spread over three sections: Rebuilding the Mechanical Models in MuJoCo; Building the Mechanical Model from Robot CAD; SNS-Simscape Block Programming |
| Methods, models (6.2.2) | Models: Li-Deng Walker and the W2L Controller; Controllers for the Gait2392 Human Model; Gait2392 Robot Counterpart; Converted Robot CAD Model; Demonstration Models; **Force, Damping, and Stiffness Models (6.2.2.6)** | No models section as such; table of model configurations; nothing on damping, stiffness, the ideal tension actuator, or the hysteresis and motor-voltage-to-pressure adapters |
| Methods, tests (6.2.3) | Curriculum (6.2.3.1); Automated Execution and Experimental Protocols (6.2.3.2); **Replication of Existing Models from the Literature (6.2.3.3)** | Methods for Choosing, Scoring, and Replaying Trials; Testing Bilateral Coordination with the Feet Off the Ground; Tracing a Timing Error in the Six-Synergy Controller; Contact Feedback and Locomotion; Speeding Up Repeated Controller Trials; Adding Compliant-Tendon Muscles |
| Results (6.3) | **Stage 4 on the BiW2Lvar+ Human Model (6.3.1); Stage 4 on the CAD Robot (6.3.2); Resetting and Non-Resetting Deletions (6.3.3); Computational Performance (6.3.4)** | No separate Results section; results sit inside the methods sections |
| Discussion (6.4) | **Validation of Tools; Transferring Between Models; Modifying Sensory and Mechanical Support; Opportunities for Further Integration; Opportunities for Further Investigation** | Transferring Neural Controllers Between Mechanical Models; Distinguishing Neural Drive from Mechanical Support; What the Tools and Models Allow |
| Pointers from 6.3.2 and 6.3.3 to Appendix D | Present (not yet checked section by section) | Not applicable (no such sections) |

## 3. Figures in Chapter 6

| Shared (6) | Only in Codex (4) | Only in ZCode build 16 (7) |
| --- | --- | --- |
| `OurWalker.png`, `LI_DENG_FALL_FRAME.png`, `simulation_workflow_authoritative.pdf`, `gait2392_human_models.pdf`, `gait2392_robot_models.pdf`, `sns_library.pdf` | `robot_routes_selected.pdf`, `biw2l_lumbar_moments.pdf`, `biw2l_lumbar_kinematics.pdf`, `cad_bpa_comparison.pdf` | `sns_knee_reflex_authoritative.pdf`, `sns_cup_reflex_authoritative.pdf`, `controller_retest_and_optimization.pdf`, `biw2lvar_air_aligned_authoritative.pdf`, `syn6_suspended_kinematics.pdf`, `w2l_feedback_short.pdf`, `cad_supported.pdf` |

Codex's chapter drops both Simulink demonstration figures (knee reflex and cup reflex) that were corrected against the Simulink builders on 28 October. ZCode's chapter lacks the lumbar and CAD results figures. The file name `robot_routes_selected.pdf` carries the word "selected".

## 4. Appendices

- A, C, E: same headings in both.
- B: ZCode's has the spiking-mirror sections (pages 256 to 262: adapting integrate-and-fire cells, calibrating transmission, rhythm and motion with the spiking controller, AnimatLab conversion variants). Codex's B ends at the connectome of the W2L model.
- D: Codex's is the longer one (883 source lines against 587). Sections only in Codex's D: BiW2Lvar+ stepping with constant half-weight support at the torso (315); BiW2Lvar+ stepping with lift at the pelvis (321); supported stepping with the ground-refined BiW2Lvar controller (327); load compensation in the pneumatic arm (307); recruitment of the lumbar muscles by the leg rhythms (313); transfer of published rat perturbations to the walker and human models (366); MuJoCo timing and harness-assisted Gait2392 under spiking neurons (368); spiking single-joint demonstrations (370); force and joint-resistance comparisons (381). Sections only in ZCode's D: pressure-driven robot counterpart under the signals section (310); the spiking copy that reproduced the rhythm and the harness-supported stepping (349); Simulink demonstrations (351); verifying the Simulink-MuJoCo interface (296).

## 5. What follows for the combination

1. Take Codex's Chapter 6 section list as the frame, because it is the directive list.
2. Put back into it the seven ZCode figures and their verified captions, the paragraph with the in-air and contact pathway results of 10 December, and the passages the ZCode chapter states more clearly (to be judged passage by passage).
3. Carry every number unchanged from whichever draft it comes from, and list each number that comes from Codex's build as carried, not re-verified.
4. Pointers from 6.3.2 and 6.3.3 go to Appendix D sections that exist in the ZCode Appendix D; Codex-only Appendix D sections are listed as to port, not pointed to.

Not compared: the text inside the sections, the tables, and the bibliography. These come with the combined chapter.
