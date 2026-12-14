# Per-directive check, pass of 12 and 13 December 2026 (build z58, not delivered)

Line numbers refer to the working copy Draft_ZCode_20261203 (chapters and main.tex) and, for item 10, to the demos folder.

## 1. Apply the 50 annotations of the old Appendix D (now Appendix E.1)
- `chapters/96-AppendixE.tex:10` annotation 4 and 5: frames come first; numbered heading
- `chapters/96-AppendixE.tex:14` annotation 6: which muscles, why
- `chapters/96-AppendixE.tex:38` annotation 12: wrapping, via, and moving points explained
- `chapters/96-AppendixE.tex:51` annotation 14: measured moment arms of all quadriceps paths
- `chapters/96-AppendixE.tex:74` annotations 7 and 10
- `chapters/96-AppendixE.tex:78` annotations 8 and 9: which joints, what the restraints are
- `chapters/96-AppendixE.tex:86` annotations 15 to 21
- `chapters/96-AppendixE.tex:134` annotation 22: errors with their size against the force range
- `chapters/96-AppendixE.tex:146` annotation 27: order switched
- `chapters/96-AppendixE.tex:159` annotation 28: cost as a table
- `chapters/96-AppendixE.tex:178` result moved from prose into a table
- `chapters/95-AppendixD.tex:272` annotation on the caption: 'noted below' removed

## 2. Tabulate results that are written in prose
- `chapters/97-AppendixF.tex:750` step response of the worked pathway
- `chapters/97-AppendixF.tex:771` solved conductances for three controllers
- `chapters/97-AppendixF.tex:787` what the script verified for each design

## 3. Connectomes are missing in parts of the appendices
- `chapters/95-AppendixD.tex:392` existing W2L connectome, kept in the neuron appendix
- `chapters/95-AppendixD.tex:401` existing conductance plot, kept

## 4. Appendices in the order of first reference
- `main.tex:239` A: muscle calculations
- `main.tex:240` B: model geometry (was C)
- `main.tex:241` C: SADb records (was E)
- `main.tex:242` D: neuron equations (was B)
- `main.tex:243` E: tools (new)
- `main.tex:244` F: results (new)

## 5. Appendix B (now D): nonspiking model first, spiking model and its reductions after
- `chapters/95-AppendixD.tex:4` intro no longer limited to AnimatLab and Gait2392
- `chapters/95-AppendixD.tex:6` D.1
- `chapters/95-AppendixD.tex:258` D.7.1
- `chapters/95-AppendixD.tex:291` D.7.2, Wilson and Cowan
- `chapters/95-AppendixD.tex:300` D.7.3
- `chapters/95-AppendixD.tex:304` D.7.4, Kuramoto

## 6. Appendix B (now D) covers the three sources
- `chapters/95-AppendixD.tex:72` resistor-capacitor network form (Gemini items 1 to 3)
- `chapters/95-AppendixD.tex:111` proprioceptive and load terms, foot contact and group Ib (Gemini items 4 to 10)
- `chapters/95-AppendixD.tex:119` general symbolic solve (ZCode worked example)
- `chapters/95-AppendixD.tex:174` four layers of bounds (ZCode worked example)
- `chapters/95-AppendixD.tex:182` transfer functions and Elmore delay (Gemini items 11, 13, 14; worked example)
- `chapters/95-AppendixD.tex:217` Jacobian, loop gain, two kinds of instability (worked example)

## 7. General symbolic solution in the neuron appendix; worked example after the controller is described
- `chapters/95-AppendixD.tex:133` gain form
- `chapters/95-AppendixD.tex:144` rise from a held voltage
- `chapters/95-AppendixD.tex:154` pool scale
- `chapters/97-AppendixF.tex:737` worked example, placed after the staged-calibration section
- `chapters/97-AppendixF.tex:170` the controllers and their tuning come first

## 8. Split the old Appendix D between tools and model results
- `chapters/96-AppendixE.tex:1` tools
- `chapters/97-AppendixF.tex:1` results

## R1. Every heading is numbered
- `main.tex:159` four numbered levels
- `main.tex:160` bookmarks to the fourth level
- `chapters/97-AppendixF.tex:35` last heading given a label

## R6. 'law' is not used (protected or named uses listed in the report)
- `chapters/93-AppendixB.tex:225` 'Hooke-law spring' replaced
- `chapters/15-background.tex:60` literature wording

## R7. Pointers are numbered
- `chapters/92-AppendixA.tex:27` Appendix A
- `chapters/92-AppendixA.tex:209` Appendix A
- `chapters/93-AppendixB.tex:14` Appendix B
- `chapters/93-AppendixB.tex:351` Appendix B
- `chapters/93-AppendixB.tex:375` Appendix B
- `chapters/97-AppendixF.tex:614` Appendix F
- `chapters/94-AppendixC.tex:32` broken table reference repaired
- `chapters/09-glossary.tex:54` glossary

## R9. Methods, results, and discussion kept apart
- `chapters/97-AppendixF.tex:1064` spiking results moved to the results appendix
- `chapters/97-AppendixF.tex:1089` moved with their tables and figure
- `chapters/95-AppendixD.tex:314` implementation and calibration stay with the neuron equations

## R12. File and model names in the path macro (body text; captions keep the non-linking macro)
- `chapters/95-AppendixD.tex:172` example
- `chapters/96-AppendixE.tex:89, 306` example

## Word rules applied outside the protected chapter
- `chapters/70-overall.tex:58` 'landing' replaced
- `chapters/30-torque.tex:783` 'angular-domain' removed from a caption
- `chapters/50-database.tex:16` 'checked' replaced
- `chapters/10-introduction.tex:16` 'we' removed
- `chapters/15-background.tex:286` 'we know' removed

## 10. Knee and arm reflex demonstrations repaired and rerun
- `reflex_dirusso_network.m:1` builds the 14-cell circuit through the GUI
- `sns_build_biological_knee_in.m:11` knee builder
- `sns_build_gui_arm_in.m:12` arm builder
- `run_gui_knee_trials_in.m:12` knee trials
- `run_gui_arm_trials_in.m:9` arm trials

## 11. Curriculum and resetting / non-resetting deletion results moved from prose into tables (Ben, second request)
- `chapters/97-AppendixF.tex:219` stages of the curriculum: test and result of each stage
- `chapters/97-AppendixF.tex:251` torso-support conductance trials
- `chapters/97-AppendixF.tex:274` constant half-weight lift at the torso
- `chapters/97-AppendixF.tex:313` tensions of the six trunk muscles
- `chapters/97-AppendixF.tex:346` trunk recruitment on and off
- `chapters/97-AppendixF.tex:367` standing response to the push
- `chapters/97-AppendixF.tex:395` stepping with support at the pelvis
- `chapters/97-AppendixF.tex:425` strides of the pelvic-support trial
- `chapters/97-AppendixF.tex:538` 2 nA pulses at the hip-flexor pattern cell or iliacus motor neuron
- `chapters/97-AppendixF.tex:845` W2L pathway interventions: strikes, phase, displacement

## 12. Figures with rhythm, pattern, motor-neuron, and joint activity; kinematic overlays of the models (Ben, third request)
- `chapters/97-AppendixF.tex:80` reduced Deng circuit, four controls of Table F1: rhythm, hip and knee-ankle pattern cells, hip motor neurons, hip, knee, ankle
- `chapters/97-AppendixF.tex:201` BiW2Lvar+ Stage 4, W2L model, and AARL biped against the human walking stride
- `chapters/97-AppendixF.tex:238` four stage trials: leg rhythm and knee pattern cells, lumbar bending and rotation pattern cells, lumbar motor neurons, knee muscles, knee, foot force
- `chapters/97-AppendixF.tex:866` intact and four interventions: rhythm-generator voltage, hip, knee, heel force, travel
- `chapters/97-AppendixF.tex:887` AARL biped: rhythm and pattern cells, four motor neurons, knee, foot load
- `chapters/97-AppendixF.tex:840` limit of the W2L recordings stated in the text
- `chapters/97-AppendixF.tex:200` unverified sign disclosed in the caption
- `chapters/60-sns.tex:439` pointer from Chapter 6 to the two deletion figures

## 13. Static analysis of Li's walker, placed in an appendix, written as plain LaTeX (Ben, requests of 12 and 13 December)
- `chapters/97-AppendixF.tex:100` the analysis is a subsection of Appendix F, before the staged experiments
- `chapters/97-AppendixF.tex:102` what was computed and by which script; nothing stepped forward in time
- `chapters/97-AppendixF.tex:109` standing torque needed and supplied, on two feet and on one
- `chapters/97-AppendixF.tex:130` how far each motion goes and what ends it
- `chapters/97-AppendixF.tex:153` time of a sideways fall against the step of the recorded walk
- `chapters/97-AppendixF.tex:148` recorded step timing read from Li's own data file (li_record_timing.py)
- `chapters/97-AppendixF.tex:168` limit stated: the body needs a harness or rails against sideways fall
- `chapters/97-AppendixF.tex:85` pointer from the paragraph on the archived replay
- `chapters/97-AppendixF.tex:188` row of the test index table
- `chapters/60-sns.tex:420` pointer from Chapter 6

