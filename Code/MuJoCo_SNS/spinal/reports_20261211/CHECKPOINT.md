# CHECKPOINT: combined BiW2Lvar+ campaign (2026-12-11)

Results are written here as they land. Tables of every trial: TABLES.txt. Goal and stop rules: GOAL.md.
Folder: `D:\temp\queue_20261211\`. Trials: `combo\runs\<name>\` (config.json, config.result.json, config.aligned.npz,
config.neurons.npz = 177 recorded cells). Tools: `combo\launch.py` (spec -> trials), `combo\measure.py` (travel, step
length, reach, landing pose, ranges), `combo\trace_phase.py`, `combo\events.py` (one stride as a time line),
`combo\phase_design.py` (Deng 2022 lead-lag sweep).

## 1. Combined driver (RUN, works)
`combo\combo_run.py` is Codex's stage driver (`D:\temp\biw2l_lumbar_campaign_dec10\coupled\run.py`, their file untouched)
plus: new leg synapses (`experiment.leg_edges`), per-step scaling of existing synapses (`experiment.edge_scale`),
group multipliers, rig settings (`experiment.rig`: tether spring and damper, vertical, lateral, rotation springs) and
recording of every rhythm, pattern, posture-input and bank cell.

## 2. Replay of Codex's stages on the combined driver (RUN, five trials, `rp_s1`, `rp_s2`, `rp_s3`, `rp_s4`, `rp_torso50`)
| Trial | Result on the combined driver | Codex's saved result |
| --- | --- | --- |
| Stage 1, air, sensory input and Ia inhibitory cells off | accepted; 5 and 5 knee cycles; period 1.792 s; hip ranges 26.36 and 26.52 deg | same numbers (1.792 s, 26.36, 26.52) |
| Stage 2, air, sensory input on | accepted; 5 and 5 cycles; period 1.755 s; hip ranges 36.15 and 36.20 deg | same numbers |
| Stage 3, standing | accepted; pelvis tilt 4.42 deg; sway 0.036 m; smaller foot share 0.419 | same numbers |
| Stage 4, supported stepping | accepted; 5 right and 4 left cleared swings; spring 1.3 % + lift 35 % of body weight; travel 0.04 m in 8 s; step length -4 mm; toe 168 mm behind the pelvis at landing; hip 12 deg flexed and knee 55 deg flexed at landing | accepted; 5 right and 4 left onsets; 36.4 % support |
| Torso lift 50 % | NOT accepted by the evaluator's gates (contact, movement, clearance); travel -0.18 m; hip ranges 136 and 111 deg | their saved evaluator result is also NOT accepted; their report quotes a separate force-and-mesh gate with 4 and 4 swings |

So the combined model behaves like both parents, and the stage-4 result is the in-place stepping of 10 Dec.

## 3. When the cells fire in the step cycle (RUN, `events.py runs\rp_s4\config 5.0`)
One stride of the right leg, phase 0 = onset of the right extensor rhythm cell, cycle 1.754 s:
- 0 %: RG_E_r on. 12 %: PF_KNEE-E_r and PF_HIP-E_r on (0.22 s after the rhythm cell).
- 49.5 %: RG_F_r on. 60 %: PF_KNEE-F_r and PF_HIP-F_r on. 72 %: right foot leaves the ground (single support on the left).
- 94 %: hip most flexed, 22 deg. 100 %: RG_E_r on again. 101 %: right foot touches (40 to 55 N).
- 112 %: PF_KNEE-E_r on, 0.19 s AFTER the foot touches. 121 %: right foot takes full load. 172 %: it lifts again.
- Foot force record: right foot carries 450 to 630 N alone, then the left foot 430 to 650 N alone; stance is 71 % of the cycle.
Measured, so the earlier sentence is now fact: the knee-extensor pattern cell starts after the foot has touched.
The bank cells (HUNT_BANK_E_0..5, F_0..5) are slow ramps that rise through their whole half-cycle and peak at its end;
none of them is a late-swing burst. They are not used.

## 4. Deng 2022 lead and lag (RUN, `phase_design.py`)
Pending: sweep of rhythm-to-pattern synapse (0.15 to 1.3 times 0.524 uS) against the pair's mutual inhibition
(0.35 to 2.8 times 2.749 uS) on the deafferented combined network, knee pair and hip pair.

## 5. Reference kinematics: twice-per-stride content (RUN, `combo\ref_kinematics.py`)
Amplitude of the two-per-stride component over the one-per-stride component of each joint angle:
| Joint | Ong walking, 10 references, 20 strides | Arnold running, 66 strides | Our stage-4 trial |
| --- | --- | --- | --- |
| Hip | 0.36 (8.6 over 23.5 deg) | 0.27 | 0.52 |
| Knee | 0.74 (17.8 over 24.9 deg) | 0.76 | 0.48 |
| Ankle | 0.70 (6.7 over 9.5 deg) | 0.88 | 1.12 (range 13 deg against 33; one-per-stride part 3.2 against 9.5 deg) |
At 2.0 m/s the knee's two components are equal (18.6 and 18.9 deg).

## 6. Isolated circuit, deafferented, type-Ia inhibitory interneurons at 0.0 mV over the run (RUN)
`combo\phase_design.py`, `combo\pair_detail.py`, `combo\pf_free.py`. No body, no sensory input.
- The knee pair and the hip pair are wired identically and behave identically.
- Pattern cells are plain leaky cells (persistent-sodium conductance 0; rhythm cells 12 uS). Deng 2022's pattern cells
  have the rhythm cells' persistent-sodium current (his Table A1), which is what gives his pattern pairs a rhythm of their own.
- Sweep, rhythm-to-pattern synapse 0.15 to 1.3 times 0.524 uS against the pair's mutual inhibition 0.35 to 2.8 times
  2.749 uS: all 49 settings lock one burst per stride. Extensor pattern onset is 4.2 to 20.9 % of the cycle AFTER the
  rhythm cell (never before); its offset is 11 to 29 % BEFORE the rhythm cell's offset.
- Weaker mutual inhibition releases the extensor pattern cell earlier: onset 11 % (base) -> 5 % (0.35 times) -> 4 % (0.2 times).
- Giving the pattern cells the rhythm cells' persistent-sodium current made them tonically active, not bursting; not used.
- Changing a pattern cell's capacitance alone has no effect; the compiled step uses the precomputed membrane factor.
- Biarticular layers (right leg), inputs and outputs in uS, at base settings (phase 0 = rhythm extensor onset):
  - PF_BI_JOINT_HAM (BFP analog -> semimem 0.163, semiten 0.155, bifemlh 0.204): from PF_HIP-E 0.017 and PF_KNEE-F 1.198;
    bursts 68 to 9 %, peak at the end of swing.
  - PF_BI_JOINT_RECT (RF analog -> rect_fem 0.096): from PF_HIP-F 0.29 and PF_KNEE-E 0.219; weak (0.86 mV top), two small humps.
  - PF_BI_JOINT_GAS (GA analog -> med_gas 0.013, lat_gas 0.005): from PF_KNEE-F 1.846 and the ankle plantarflexion layer 0.554;
    bursts 68 to 8 %, peak at the end of swing.
- So every knee-flexor drive (knee flexor pattern cell, BFP layer, GA layer) peaks at the end of swing or at touchdown and
  lasts about 8 % past touchdown; the knee-extensor pattern cell starts 11 % after touchdown.
- Deng 2023 targets (its Figure 3): one period for all joints; hip pattern layer 5.74 % behind the rhythm, knee 6.35 %
  ahead, ankle 8.32 % ahead. Its Figure 1: the BFP and RF layers receive from both the hip and the knee pattern layers.

## 7. Ben's three rulings of about 01:30 (binding)
- The joint timing targets come from the HUMAN benchmark once afferents are re-enabled, not from Deng's rat numbers.
  The deafferented timing is designed so that the afferented joint timing matches the human reference.
- Biarticular layers are in the network (section 6). Whether they receive from the rhythm cells directly or from the
  uniarticular hip and knee pattern cells is my decision, to be made from the analysis.
- Trial time: 110 to 135 s with five in parallel. Ben: "Run 300 if you need to." Search of 300 trials launched about 01:30.

## 8. Kinematic overlay against the human reference (RUN, `combo\overlay.py`)
One right stride of `rp_s4` averaged over three, phase 0 = loading onset (human = Ong 0.75 m/s, stance 0 to 60 %):
| Event | Human | rp_s4 | Timing error |
| --- | --- | --- | --- |
| Hip most flexed | 38 deg at 80 % | 22 deg at 92 % | 12 % late |
| Hip most extended | -20 deg at 54 % | -16 deg at 60 % | 6 % late |
| Knee most flexed | -71 deg at 71 % | -76 deg at 91 % | 20 % late |
| Knee most extended | -5 deg at 52 % | -2 deg at 49 % | 3 % early |
| Ankle peak dorsiflexion | 19 deg at 45 % | 28 deg at 18 % | 27 % early |
| Ankle peak plantarflexion | -1 deg at 61 % | +16 deg at 99 % | never plantarflexes |
| Ranges hip, knee, ankle | 58, 65, 20 deg | 38, 74, 12 deg | |
The trial knee is -63 deg at loading and extends through stance to -2 deg at 50 %; the human knee is -12 deg at loading,
bends once in swing (peak 71 %) and is straight again by 90 %. The trial is still -72 deg at 95 %.
Deafferented targets in rhythm time (0 = loading): knee-extensor drive 87 to 115 % (ours 12 to 64 %); knee-flexor drive
58 to 73 % (ours 60 to 116 %); hip-flexor drive 55 to 85 % (ours 60 to 116 %).

## 9. Ten single-knob coupled trials (RUN, `k_*`, spec_knee1.json, table in out\measure_knee1.json)
Base: Codex stage 4: accepted 5/4, landing hip 12 deg flexed, knee 55 deg flexed, toe 168 mm behind the pelvis.
| Change | Result |
| --- | --- |
| Knee pair release both directions x0.35 | accepted 5/4; knee -57; no step |
| Interneuron-to-knee-pattern x0.35 only | accepted 5/4; knee -54; no step |
| Hip-flexor to RF layer x2, x4 | NOT accepted (movement, clearance); 1/0 and 0/0 swings |
| RF layer to motor x2 | accepted 5/4; knee -55 |
| RF layer to motor x4 | NOT accepted (movement); 4/3 |
| BFP layer to motor x0.5 | NOT accepted; 1/1 |
| Knee-flexor pattern to bifemsh x0.5 | NOT accepted (movement, clearance); 3/2 |
| Hip-flexor pattern to motor x1.5 | NOT accepted; 1/0 |
| Combined: hip-flexor to RF x3, RF to motor x3, release x0.35 | accepted 3/3; knee -43; toe 110 mm behind the pelvis; lean -15.7 deg |
Six of ten single changes break the stepping. The network sits near a threshold, so the design comes from a search.

## 10. Search of 300 trials on the stage-4 setup (STOPPED at 25 trials; out of order, see section 12)
`combo\tune.py landing 300 5`: Optuna over ten factors on eleven synapse groups (hip-flexor to RF layer, RF layer to motor,
knee-extensor to RF layer, BFP-pair inhibition onto the RF layer, knee-flexor to BFP layer, BFP layer to motor,
knee-flexor pattern to bifemsh, knee pair release, hip-flexor pattern to motor, knee-extensor pattern to vasti).
Score: deficits at touchdown against the human benchmark (hip at least 27 deg flexed, knee at most 15 deg flexed, toe at
least 440 mm ahead of the pelvis), hip and knee ranges, minus 20 when accepted, plus 60 per missing swing below three.
Results append to `out\tune_landing.jsonl`; trials in `combo\runs\landing_NNN\`; log `out\tune_landing.log`.
Seeds: base (all 1.0), the combined trial above, and a stronger one.
What happened, corrected record:
- The stop rule was written down only after the launch. It was: success when an accepted trial scores 8 or less, no 10 %
  gain over 80 trials after 30, 300 trials, the 04:30 cap, or a stop file.
- The knee term of the first score was wrong (it punished straight knees and ignored bent ones). The watcher took a trial
  with the knee bent 53 deg for a success and stopped the search after 25 trials. Term corrected in `combo\scorelib.py`.
- Re-ranked with the corrected score, best of the 25: `landing_014` 29.1 (accepted 5 and 3 swings; knee bent 18 deg, hip
  23 deg flexed, toe 116 mm ahead of the pelvis, trunk leaned back 22 deg); `landing_008` 29.5 (knee bent 20 deg);
  `landing_010` 41.8 (knee bent 53 deg). These 25 trials are the only coupled evidence that the rectus pathway
  (hip-flexor pattern cell to rectus layer to motor cells, about 3 to 5 times base) straightens the knee at touchdown.
- The relaunch `landing2` (01:51) died on its first trials: the corrected score returns one number where `tune.py`
  expected two. Zero new trials. Fixed 02:13; not relaunched, because Ben ruled the order (section 12).

## 11. Step 1, timing only: search on the deafferented network, no body (RUNNING from 02:17)
Ben (02:00): the work has to separate timing from feedback, then in-air afferents, then ground-contact afferents. The
curriculum already has these as stages 1 (air, sensory input and type-Ia inhibitory cells off), 2 (air, sensory input on)
and 3 to 4 (ground). The search of section 10 ran on stage 4, so it mixed timing with feedback.
Tool `combo\tune_timing.py` (3 to 4 s per trial; 4 workers). Network: the stage-1 build, every synapse to or from the
type-Ia inhibitory interneurons and every sensory cell cut.
Targets from the reference file (Ong 0.75 m/s, 7-sample moving average): flexors are needed while the joint moves toward
flexion, extensors while it moves toward extension; the knee's loading yield (93 to 106 %) belongs to the extensors and
the ankle's stance dorsiflexion (to 63 %) to the plantarflexors, which brake them. Phase 0 = onset of the extensor rhythm
cell, which is where the coupled trials put touchdown (1 % after it).
| Group | Needed, % of stride | Duration |
| --- | --- | --- |
| Hip flexors | 55 to 81 | 26 % |
| Hip extensors | 81 to 154 | 74 % |
| Knee extensors | 0 to 37, 46 to 52, 72 to 100 | 71 % |
| Knee flexors | 37 to 46, 52 to 72 | 29 % |
| Ankle plantarflexors | 0 to 63 | 79 % |
| Ankle dorsiflexors | 64 to 100 | 21 % |
Drive of a group = sum of (excitatory conductance x open fraction of the synapse) into its motor cells, scaled by its own
modulation; synapses open linearly between 0 and 5 mV of the presynaptic cell, so a pattern cell at 2.7 mV opens 54 %.
Score = miss inside the window + spill outside it, averaged over the six groups and both legs, plus 0.5 x weakness (motor
voltage swing below 0.4 mV), plus 2 for an irregular rhythm.
Base network, right leg: hip flexors on 71 to 102 %, hip extensors 19 to 52 %, knee extensors 19 to 52 %, knee flexors
70 to 105 %, ankle plantarflexors 22 to 40 %, ankle dorsiflexors 70 to 102 %; score 0.93. Every burst is a half-cycle
long, and the knee pair is about a third of a cycle late.
Knobs (27): rhythm-to-pattern and pair inhibition for the hip, knee and ankle pairs; the pattern cells' own rhythm
(persistent-sodium conductance 0 to 12 uS, its time constant 0.05 to 0.63 s, its switch-off voltage 0 to 2 mV); the
rectus, hamstring and gastroc biarticular layers' inputs and outputs; direct rhythm-to-biarticular synapses (0 to 0.8 uS,
Deng 2023's alternative); and five pattern-to-motor groups.
Stop rule, stated before the launch: best score 0.25 or lower; no 3 % gain over 150 trials after 300; 3,000 trials or
04:30; or the file `out\STOP_TIMING`. Results: `out\tune_timing_t1.jsonl`, best so far `out\best_timing_t1.json`,
log `out\tune_timing_t1.log`, rank with `tools\rank_timing.py out\tune_timing_t1.jsonl 8`.
First reading (84 trials, 1.4 min): best 0.526 (trial 59) against 0.93 for the base. Knee flexors on 29 to 73 % (human
37 to 72), knee extensors 71 to 29 % (human 72 to 37), ankle dorsiflexors 54 to 100 %. Hip extensors still start at 7 %
instead of 81 % before. The best settings give the hip and knee pattern cells their own rhythm (persistent sodium 0.80
and 0.55 of the rhythm cells' 12 uS, switch-off voltage 0.52 mV) and use the direct rhythm-to-biarticular synapses
(0.55 and 0.41 uS). Not final.
Workflow: `dwfrun-bc788c67-80e2-4801-96cf-a6261cc227c6` (supersedes `dwfrun-08cf2251-8c20-40e7-9f32-0cdb0743bb45`) waits
for the search, ranks it, then parks for the design decision.

## 12. Ben's rulings of 02:00 (binding) and the corrected order
- "how does a backward knee angle sign even happen?" It is not backward: the knee is negative when bent (the converted
  model kept the OpenSim sign, the same as the reference files); the hip is positive when bent. `audit_signs.py`, run
  02:04: knee 4 of 4 anchors agree. Its hip rows read 0 of 4 against the raw file because the table predates the hip fix
  of 12-09 (the runner measures the hip and negates nothing); the table is to be updated.
- "What do you mean landed?" Touchdown: the moment a foot comes down and touches the ground at the end of its swing.
  Use that word.
- "don't we need to separate afferent feedback from timing, then in air afferent, then ground contact afferent?" Yes.
  Order: step 1 timing only (section 11); step 2 in-air afferents on the body (stage 2), step 1's synapses fixed, only
  sensory gains change, joint timing against the human reference; step 3 ground-contact afferents (stages 3 and 4), only
  contact gains change; then the harness weaning.

## 13. Second deafferented search (RUN, `combo\tune_timing.py t2 3000 4`, stopped by its plateau rule at 300 trials, 02:29)
Changes from the first search: a biarticular muscle counts at one joint only (hamstrings at the hip, rectus femoris at
the knee, gastrocnemii at the ankle), and two new routes from the knee-extensor pattern cell (to the hamstring layer,
0.4 uS at knob 1; to the gluteus maximus cells, 0.1 uS at knob 1).
Best `timing_0261`, score 0.433 (first search 0.485, base 0.93). Right leg, onset and offset in % of stride:
| Group | Design | Human | State |
| --- | --- | --- | --- |
| Hip flexors | 54 to 100 | 55 to 81 | starts right, lasts too long |
| Hip extensors | 8 to 55 | 81 to 154 | still starts 73 % late |
| Knee extensors | 0 to 27 and 74 to 100 | 0 to 37, 46 to 52, 72 to 100 | close |
| Knee flexors | 31 to 74 | 37 to 72 | close |
| Ankle plantarflexors | 10 to 56 | 0 to 63 | 10 % late at the start |
| Ankle dorsiflexors | 0 to 4 and 54 to 100 | 64 to 100 | starts 10 % early |
Design: rhythm-to-pattern x0.99 (hip), 1.76 (knee), 1.77 (ankle); pair inhibition x1.47, 0.83, 0.70; own rhythm of the
pattern cells: persistent sodium 7.8, 6.1 and 2.3 uS (rhythm cells 12), time constant 0.54 s, switch-off 0.22 mV; direct
rhythm-to-biarticular synapses 0.24 and 0.16 uS; rectus layer from hip-flexor x4.57, from knee-extensor x1.77, to motor
x5.87; hamstring layer from knee-flexor x0.30, from hip-extensor x27.4, to motor x0.95; gastroc layer from knee-flexor
x1.22, to motor x5.72; knee-extensor to vasti x0.85; knee-flexor to short biceps x0.65; hip-flexor to iliacus x1.67;
ankle plantarflexion cell to soleus x15.8, dorsiflexion cell to tibialis anterior x0.37. The two new routes stayed
almost unused (0.02 and 0.009 uS). Six hand-set variants with those routes strong (`combo\variants.py`,
`out\variants_261.txt`) did not start the hip extensors before phase 0 either: nothing in the wiring carries a
late-swing hip-extensor drive strong enough. Open.

## 14. The designed timing on the body, in air (RUN, `combo\runs\c1_b0261`, `c2_b0261`; base replays `rp_s1`, `rp_s2`)
Transfer: `combo\to_coupled.py` turns a timing design into a launch spec (synapse factors, new synapses, pattern-cell
currents); `combo\combo_run.py` gained `experiment.own_rhythm` for the pattern cells' persistent sodium.
Joint angles over the stride, phase 0 = onset of the right extensor rhythm cell (coupled trials put touchdown 1 %
after it). Human values from the reference file.
| Measure | Human | Base, senses off (stage 1) | Design, senses off (stage 1) | Design, senses on (stage 2) |
| --- | --- | --- | --- | --- |
| Hip at phase 0 | 33 deg flexed | 9 deg flexed | 49 deg flexed | 6 deg extended |
| Hip most extended | -20 at 54 % | -9 at 23 % | -24 at 41 % | -25 at 91 % |
| Hip most flexed | 38 at 80 % | 14 at 81 % | 72 at 74 % | 20 at 17 % |
| Hip range | 58 | 23 | 96 | 45 |
| Knee at phase 0 | 12 deg bent | 65 deg bent | 2 deg bent | 2 deg bent |
| Knee most bent | 71 deg bent at 71 % | 65 deg bent at 0 % | 59 deg bent at 58 % | 37 deg bent at 65 % |
| Knee range | 65 | 63 | 57 | 35 |
| Period | 1.715 | 1.792 | 1.792 | 1.749 |
Score `combo\airscore.py` (timing 1 point per 4 %, angles and ranges 1 point per 2 deg): base stage 1 103, base stage 2
132, design stage 1 68, design stage 2 101.
Reading: with the senses off the designed network moves the knee the human way (straight at touchdown, bent in swing;
the base had it most bent at touchdown). With the senses on at their built-in gains the knee timing holds (most bent at
65 % against 71 %) and the hip is thrown off (most bent at 17 % instead of 80 %, straight at touchdown). So the in-air
sensory gains decide the hip timing: step 2.

## 15. Step 2, in-air afferents (RUNNING from 02:33, `combo\tune_air.py air1 80 5 c2_b0261`)
Base: the designed network at stage 2. Only sensory synapse groups change: type-Ia cells (x0 to 2), type-II cells,
the Ia and II inhibitory interneurons, the Ib group, and the timing afferents. Score: the joint-timing score of section
14; 14 or less is the success level.
Stop rule, stated before the launch: score 14 or less; no 10 % gain over 20 trials after 40; 80 trials or 04:30; or the
file `out\STOP_AIR`. Results `out\tune_air_air1.jsonl`, best so far `out\best_air_air1.json`.

## 16. FSA and PRC on the combined model
- FSA is the functional subnetwork approach: solving synapse conductances for a wanted response of a cell or a pathway
  (`Draft_ZCode_20261203\FSA_WORKED_EXAMPLE.tex`). NOT RUN on the combined model, and its calculation has not been
  modified. The step 1 design comes from a search scored on nerve timing against the human windows, not from the
  conductance solver. To do: set the wanted motor-cell voltages from the muscle force the human range of motion needs
  (`fsa_backsolve.py`, `hunt_training\compliant_recruitment.py`), solve, and extend the solver's equations for pattern
  cells that carry a persistent-sodium current.
- PRC (RUN, third run; the first two runs had a wrong onset threshold and were discarded without being used):
  `combo\prc.py`, output `out\prc_base.txt` and `out\prc_261.txt`. Deafferented network, 20 ms pulse into both cells of
  one pair at phases 0 to 90 % in steps of 10 %. Shift of the next onset in percent of the cycle; negative = later.
| Pulse into | Amplitude | Base network | Design `timing_0261` |
| --- | --- | --- | --- |
| Rhythm pair | 1 nA | 0.1 % everywhere; -1.2 % at 50 %, -0.9 % at 90 % | the same |
| Rhythm pair | 2 nA | -5.3 % at 50 %, -4.2 % at 90 %, 0.1 % elsewhere | the same |
| Rhythm pair | 4 nA | -9.5 % at 50 %, -7.4 % at 90 %, 0.1 % elsewhere | the same |
| Knee or hip pattern pair | 1 to 4 nA | rhythm never moves (0.1 %); pattern cell back on its old phase at once | rhythm never moves (0.1 %); at 4 nA a pulse at 60 to 70 % removes one burst of the knee-extensor pattern cell (-66 % then -95 %), which is back in lock at the next cycle |
The second onset after the pulse has the same shift as the first, so a shift persists and does not grow. Reading: the
rhythm pair is hard to reset (a pulse only delays it, by at most a tenth of a cycle, and only near its two switching
points); nothing a pattern layer does can move the rhythm; the designed pattern cells keep their own phase after a
pulse of up to 2 nA.

## 17. In-air ablations of the designed network (RUN 02:49 to 02:54, trials `ab_*` in `combo\runs`)
Question: with the senses on, what throws the hip off (most bent at 17 % instead of 80 %)? Stage 2, design
`timing_0261`, each trial cuts one thing. Score is the joint-timing score (section 14; lower is better).
| Trial | Cut | Score | Hip most bent | Hip most extended | Knee most bent | Hip range | Knee range |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Human | | | 38 at 80 % | -20 at 54 % | 71 at 71 % | 58 | 65 |
| c2_b0261 | nothing | 101 | 20 at 17 % | -25 at 91 % | 37 at 65 % | 45 | 35 |
| ab_sensorcells | every sensory synapse | 75 | 41 at 0 % | -21 at 53 % | 28 at 71 % | 63 | 26 |
| ab_hipports, ab_allports | joint-feedback ports to zero | 101 | unchanged | unchanged | unchanged | 45 | 35 |
| ab_hiplayer | hip feedback layers' synapses | 111 | 16 at 19 % | -24 at 90 % | 34 at 65 % | 39 | 32 |
| ab_lumbarctrl | stage-2 lumbar controls off | 105 | 18 at 18 % | -22 at 90 % | 35 at 64 % | 39 | 33 |
| ab_off_ib | Ib family | 100 | 20 at 17 % | -25 at 91 % | 38 at 65 % | 45 | 36 |
| ab_off_iain | Ia and II inhibitory interneurons | 91 | 24 at 3 % | -19 at 55 % | 23 at 69 % | 43 | 21 |
| ab_off_iix | IIX cells | 103 | 19 at 17 % | -24 at 91 % | 35 at 64 % | 43 | 33 |
| ab_off_pt | timing afferents | 101 | 20 at 17 % | -25 at 91 % | 37 at 65 % | 45 | 35 |
| ab_off_af | timing ports | 79 | 31 at 17 % | -25 at 86 % | 44 at 64 % | 56 | 42 |
| ab_only | all but IIX, timing afferents and ports | 77 | 42 at 5 % | -17 at 57 % | 25 at 69 % | 59 | 23 |
Reading: cutting every sensory synapse gives the human hip and knee phases (53 % and 71 %) but a small knee swing (26 deg).
The joint-feedback ports, the hip feedback layers and the lumbar controls play no part. The Ia and II inhibitory
interneurons and the timing ports are the two families that move the hip; each alone only partly. Ben's ruling "contact
never on antagonistic cells" applies here as a hypothesis to test: an inhibitory interneuron family that is on during
the antagonist's burst is what a phase-gated rule would remove.

## 18. Step 2 search with one knob per sensory family (RUNNING from 02:55, `combo\tune_air.py air2 80 6 c2_b0261`)
The first gain search (`air1`, 45 trials, stopped by hand at 02:53, best 54.4) had five knobs and no knob for the two
families found above, so it could not fix the hip. `air2` has seven: type-Ia cells, type-II cells, Ia and II inhibitory
interneurons, Ib family, IIX cells, timing afferents, timing ports (each x0 to 2).
Stop rule, stated before the launch: score 14 or less; no 10 % gain over 20 trials after 40; 80 trials or 04:30; or
`out\STOP_AIR`. Results `out\tune_air_air2.jsonl`, best so far `out\best_air_air2.json`.

## 19. Sign checker corrected (RUN)
`Code\MuJoCo_SNS\spinal\audit_signs.py`: the hip rows of its expectation table predated the hip-frame fix (the runner
measures the hip and negates nothing), and the table had not been put in the method's own sign convention. Real
activation from the keyframe pose on the repaired model (`tools\hip_activation_test.py`): gluteus maximus moves the hip
-27 deg (extension), iliacus +53 deg and psoas +53 deg (flexion), sartorius +17 deg, adductor longus +19 deg of
adduction, gluteus medius -3 deg, vastus lateralis +10 deg at the knee (extension), short biceps -93 deg (flexion).
Table rows for hip flexion and hip adduction, both legs, corrected; the audit now reads knee 4 of 4, hip 4 of 4 and
2 of 2, ankle, subtalar and lumbar all in agreement. Repository file changed; Ben commits.

## 20. Costs
The inventory step of the workflow (one subagent sweeping the folders Ben listed) used about 4.34 million tokens in
14 minutes and wrote `.zcode\diss_merge_20261211\INVENTORY.md` (203 lines). Reported to Ben at 02:58.

## 18b. Step 2 result (RUN, `air2`, 80 trials, ended 03:24 by its trial count)
Best `air2_063`, score 48.1 (base network at stage 2: 132; designed network with built-in sensory gains: 101). Sensory
synapse multipliers: type-Ia cells 0.0, type-II cells 0.25, Ia and II inhibitory interneurons 1.17, Ib family 0.06, IIX
cells 0.42, timing afferents 0.14, timing ports 0.37. In air, right leg, phase 0 = onset of the extensor rhythm cell:
| Measure | Human | Base, senses on | Design, senses on, built gains | Design, senses on, found gains |
| --- | --- | --- | --- | --- |
| Hip at phase 0 | 33 deg flexed | 2 deg flexed | 6 deg extended | 13 deg flexed |
| Hip most extended | -20 at 54 % | -17 at 23 % | -25 at 91 % | -24 at 48 % |
| Hip most flexed | 38 at 80 % | 2 at 0 % | 20 at 17 % | 38 at 16 % |
| Hip range | 58 | 19 | 45 | 62 |
| Knee at phase 0 | 12 deg bent | 63 deg bent | 2 deg bent | 2 deg bent |
| Knee most bent | 71 at 71 % | 63 at 0 % | 37 at 65 % | 57 at 71 % |
| Knee range | 65 | 61 | 35 | 55 |
| Cycle | 1.715 | 1.755 | 1.749 | 1.442 |
The seven best trials share the pattern: type-Ia afferent synapses at 0 to 0.27, the other families low, the Ia and II
inhibitory interneurons near their built gain. Reading: the knee now follows the human timing in air, and the hip
extends and flexes in the right order with a human-sized range. Two things are still off: the hip's peak flexion comes
at about 16 % (right after touchdown) instead of 80 % (late swing), and the cycle is 1.44 s instead of 1.72 s.

## 21. Step 3, on the ground (RUN 03:12 to 03:18: `combo\runs\g3_a47`, `g4_a47*`; spec `combo\a47.json`)
Carried to the ground: the designed timing plus the in-air gains of `air2_047` (score 68; the search's final best
`air2_063` was not yet known). `combo\to_ground.py` builds the spec. Human: step 640 mm, cycle 1.715 s, hip 33 deg
flexed and knee 12 deg bent at touchdown.
| Trial | Support | Evaluator | Swings r/l | Travel | Step | Cycle | Hip at touchdown | Knee at touchdown | Toe at touchdown | Hip range | Knee range | Lumbar angle |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| rp_s4 (base) | lift 35 % | accepted | 5/4 | 0.04 m | -4 mm | 1.79 s | 12 | 55 bent | 168 mm behind | 39 | 76 | -12 |
| g3_a47 (standing) | lift 35 % | not accepted | none | 0 | | | | | | 4 | 4 | |
| g4_a47 | lift 35 % | accepted | 5/4 | 0.07 m | 37 mm | 1.76 s | 26 | 2 bent | 516 mm ahead | 18 | 40 | -148 at 3.2 s, -225 at 8.3 s |
| g4_a47_lift57 | lift 20 % | accepted | 6/4 | 0.06 m | 26 mm | 1.49 s | 26 | 2 bent | 539 mm ahead | 20 | 39 | -220 |
| g4_a47_lift29 | lift 10 % | not accepted (measurement gate) | 5/5 | 0.07 m | 25 mm | 1.17 s | 29 | 2 bent | 561 mm ahead | 22 | 42 | -220 |
| g4_a47_lift0 | lift 0 | not accepted (measurement gate) | 5/5 | 0.09 m | 27 mm | 1.07 s | 30 | 2 bent | 578 mm ahead | 23 | 44 | -220 |
| g4_a47_softtether | lift 0, tether 15 N/m | accepted | 5/4 | -2.06 m | -363 mm | 1.28 s | 39 | 57 bent | 361 mm ahead | 31 | 71 | -206 |
| g4_a47_nolift | tether 15 N/m, no vertical spring | not accepted (contact, movement, ground, foot clearance) | 0/0 | 0.18 m | | | | | | 2 | 13 | -196 |
| g4_a47_softlateral | as before, lateral 2000 N/m | not accepted | 0/0 | 0.16 m | | | | | | 2 | 12 | -196 |
Reading: (1) On the ground the designed network steps with a straight knee and a long reach at touchdown. (2) The trunk
does not hold: the lumbar joint folds forward to about 220 deg in three seconds while the pelvis stays level (tilt 4 to
12 deg); the base keeps -12 deg. Hypothesis under test: the stronger hip-flexor drive recruits the psoas, which flexes
the lumbar spine when the leg is loaded, and the stage-4 lumbar restraint (5 % of its spring) cannot hold it. (3) The
stepping survives the lift dropping from 35 % to 20 % of body weight and passes the evaluator there; below that it still
swings but fails the evaluator's measurement gate; with a soft tether it slides backward (travel -2.06 m).

## 22. Trunk tests (RUN 03:28 to 03:30, `combo\spec_trunk.json`)
Stage 4, designed timing, `air2_047` gains. `tr_psoas1`: hip-flexor pattern cell to psoas at the base conductance
(x1.0 instead of x1.67). `tr_psoas03`: x0.3. `tr_lumbar1`: lumbar restraint at its full spring (x1.0 instead of x0.05).
`tr_both`: x0.3 and full restraint.
| Trial | Evaluator | Swings r/l | Travel | Step | Hip at touchdown | Knee at touchdown | Lumbar angle at 8.3 s |
| --- | --- | --- | --- | --- | --- | --- | --- |
| g4_a47 (reference) | accepted | 5/4 | 0.07 m | 37 mm | 26 | 2 bent | -225 |
| tr_psoas1 | accepted | 5/4 | 0.07 m | 38 mm | 26 | 2 bent | -225 |
| tr_psoas03 | not accepted | 0/1 | 0 | | | | -220 |
| tr_lumbar1 | accepted | 5/4 | 0.06 m | 39 mm | 26 | 2 bent | -225 |
| tr_both | not accepted | 0/1 | 0 | | | | -220 |
Result: the hypothesis is wrong. The psoas drive and the lumbar restraint do not cause the fold: every trial folds the
same way, and lowering the psoas drive also stops the stepping.

## 23. Trunk fold, second search for the cause (RUN 03:35 to 03:37, `combo\trunk2.json`)
Finding before the run: the in-air sensory gains were written for whole source families, so on the ground they also
scaled the trunk muscles' own pathways (back-muscle stretch reflex x0.12, balance ports to trunk motor cells x0.34).
| Trial | What it carries | Trunk at 8.3 s | Evaluator | Swings r/l | Step |
| --- | --- | --- | --- | --- | --- |
| g4_basegains | base network, only the sensory gains, everywhere | level (-11) | not accepted | 1/4 | -7 mm |
| g4_designbuilt | designed timing only, every sensory synapse at its built value | -209 (folded) | not accepted | 4/1 | 42 mm |
Result: the sensory gains do not fold the trunk; the leg design does, with the senses untouched. Driver addition:
`experiment.scale_skip`.

## 24. Cause of the trunk fold (from the trials' own records) and the fix (RUN 03:47 to 03:50, `combo\trunk3.json`)
Mechanism, read from `config.aligned.npz` (tools `trunk_record.py`, `trunk_generalized.py`, `trunk_balance.py`):
1. The trunk's fore-aft joint has no passive support on the ground: no spring, no damping, no limit, no applied force.
   Only the back muscles (erector spinae, 2500 N each side) and the abdominal muscles (900 N each side) act on it.
2. The trunk is held by the inherited trunk-pitch rule (`sagittal_posture`: proportional and derivative terms on the
   trunk angle driving the six trunk-muscle inputs) with its command capped at 0.5.
3. Base network: back muscles +12 to +18 N m against gravity -14 to -17 N m: a balance, with one dip to +8 N m.
4. Designed legs: at 1.5 to 1.75 s a leg burst tips the trunk (speed -0.48 rad/s). The back muscles reach the cap
   (+63 N m at 15 deg) while gravity grows to -35 N m at 15 deg and -55 N m at 31 deg. The back muscles' lever shrinks
   as the trunk bends (0.036 m at 15 deg, 0.027 m at 31 deg, about zero at 80 deg), so past about 60 deg nothing
   recovers it. The trunk wraps to -250 deg in 0.8 s.
5. In step 2 the rig holds the trunk at the torso, so this cannot show in air.
Fix tests (stage 4, designed timing, trunk-pitch rule changed as named):
| Trial | In-air gains | Rule cap | Trunk | Evaluator | Swings r/l | Step | Cycle | Hip range | Knee range |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| g4_lo63 | air2_063, kept off the trunk pathways | 0.5 | folded (-209) | not accepted | 5/4 | 22 mm | 1.69 s | 21 | 24 |
| g4_lo | air2_047, kept off the trunk pathways | 0.5 | folded (-209) | accepted | 5/4 | 37 mm | 1.75 s | 18 | 39 |
| g4_cap1 | air2_063, off the trunk pathways | 1.0 | held (-10) | not accepted (measurement, movement) | 5/4 | 9 mm | 1.67 s | 21 | 18 |
| g4_cap1_all | air2_063 everywhere | 1.0 | held (-10) | not accepted | 5/4 | 14 mm | 1.77 s | 10 | 17 |
| g4_cap1_fast | as g4_cap1, kp 30, kd 2.0 | 1.0 | held (-10) | not accepted | 5/3 | 8 mm | 1.67 s | 22 | 17 |
| g4_cap1_obl01 | as g4_cap1, abdominal share 0.1 | 1.0 | held (-10) | not accepted | 4/4 | 7 mm | 1.32 s | 17 | 17 |
Reading: (1) "hold the trunk's pitch" holds once the trunk-pitch rule may use the full drive: four of four. (2) The step
shrinks to 7 to 14 mm and the knee range to 17 to 18 deg (57 deg in air; human 65). With the trunk held, the legs step
almost in place. The trunk is held by a feedback rule on the trunk angle plus the back muscles, not by a neural pathway.

## 25. Ground-contact and type-Ib wiring tests (RUN 03:52 to 03:55, `combo\contact1.json`)
Ben's hypotheses: that contact straight to the rhythm half-centers is the wrong call; that contact should reach an
interneuron that carries type-Ib excitation before the rhythm and pattern layers; and whether type Ib was switched from
excitatory to inhibitory in step 3.
Wiring as built (tools `contact_wiring.py`, output `out\contact_wiring_stage4.txt`), right leg:
- Opposite heel contact excites the flexor rhythm cell directly: HEEL_l to RG_F_r, 6 uS. The only interneurons that
  reach a rhythm cell are InE and InF, inhibitory, 6 uS each.
- Type Ib reaches the extensor rhythm cell and the extensor pattern cells directly but tiny: 0.00185 uS from each of
  27 muscles, against 6 uS for contact and for the inhibitory interneurons.
- At the muscle, type Ib is mostly inhibitory as built: each muscle's Ib drives an inhibitory interneuron that reduces
  that muscle (-0.0425 uS onto its motor cell); its excitatory path through the group interneurons is 0.0009 uS.
- Nothing about type Ib was switched in step 3. The only change was carrying the in-air gains, which multiplied the
  whole Ib family by 0.15 (batch A) or 0.06 (final in-air gains).
Trials, all with the trunk held (rule at cap 1.0), gains of air2_063 kept off the trunk pathways; reference g4_cap1:
| Trial | Change | Trunk | Swings r/l | Step | Cycle | Hip range | Knee range | Toe at touchdown | Evaluator |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| g4_cap1 | reference, wiring as built | held (-10) | 5/4 | 9 mm | 1.67 s | 21 | 18 | 511 mm ahead | not accepted (measurement, movement) |
| g4c_heelcut | opposite heel to flexor rhythm cut | held (-10) | 5/3 | 11 mm | 1.77 s | 11 | 17 | 515 mm | not accepted |
| g4c_heel2 | the same synapses at one third | held | 5/3 | 8 mm | 1.67 s | 21 | 17 | 512 mm | not accepted |
| g4c_heel12 | the same synapses doubled | held | 5/4 | 9 mm | 1.67 s | 21 | 18 | 511 mm | not accepted |
| g4c_centralcut | type Ia, II, Ib onto rhythm cells, InE, InF, and pattern cells cut | held | 5/4 | 12 mm | 1.77 s | 10 | 17 | 515 mm | not accepted |
| g4c_ibflip | type Ib onto extensor rhythm and pattern cells and InE made inhibitory | held | 5/4 | 9 mm | 1.67 s | 21 | 18 | 511 mm | not accepted (identical to the reference) |
| g4c_ibstrong | the same synapses excitatory, 100 times stronger | held (-11) | 5/1 | 17 mm | 1.63 s | 14 | 19 | 494 mm | not accepted (contact, foot clearance) |
| g4c_ibexc50 | excitatory type-Ib path from group interneurons to motor cells x50 | held | 5/4 | 9 mm | 1.67 s | 21 | 18 | 511 mm | not accepted (identical to the reference) |
| g4c_nosens | every sensory synapse cut | held (-13 to -18) | 3/0 | 16 mm | 1.79 s | 22 | 10 | 415 mm | not accepted (contact, foot clearance) |
Reading: (1) The contact synapse onto the rhythm half-center does not set the step: cut, a third, or doubled, the step
stays 8 to 11 mm. (2) The central type-Ib synapses are inert as built (identical trials when cut, flipped, or when the
muscle-level excitatory path is made 50 times stronger); made 100 times stronger they cost the left leg its swing.
(3) With every sensory synapse cut the legs still step (3 right swings) and the trunk holds. The small step is a
property of the designed leg output on loaded legs, not of the contact wiring. Driver addition: `experiment.flip_edges`.
Air against ground, same controller (tools `muscle_air_ground.py`, after 4 s, right leg): muscle activations are close
(short biceps 0.17 against 0.18 mean; vasti 0.19 against 0.15), but the hip swings -36 to +48 deg in air and only
+23 to +44 deg on the ground, and the knee bends to 77 deg in air and 23 deg on the ground. On the ground the stance hip
never extends: the pelvis does not travel over the planted foot (travel 0.04 m in 16 s).

## 26. Fore-aft tether ladder (RUN 03:52 to 03:55, `combo\tether1.json`)
Known since 10 December (`D:\temp\queue_20261210\CHECKPOINT.md` sections 12 to 12e): the rig's fore-aft tether is a
1500 N per m spring and a 2000 N per m per s damper; under it the recorded human gait itself steps in place; it lets a
gait travel only at 15 N per m or less and 20 N per m per s or less. Trials with the trunk held (rule at cap 1.0), lift
at 35 % of body weight, gains of air2_063 kept off the trunk pathways:
| Trial | Spring N per m | Damper N per m per s | Trunk | Swings r/l | Step | Travel | Cycle | Evaluator |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| g4t_s1500_d2000 | 1500 | 2000 | held (-10) | 5/4 | 9 mm | 0.04 m | 1.67 s | not accepted (measurement, movement) |
| g4t_s1500_d200 | 1500 | 200 | held | 5/4 | 13 mm | 0.05 m | 1.76 s | not accepted (measurement, movement) |
| g4t_s1500_d20 | 1500 | 20 | held (-12) | 4/2 | 24 mm | 0.05 m | 3.37 s | not accepted (measurement, movement, foot clearance) |
| g4t_s150_d2000 | 150 | 2000 | held | 5/4 | 9 mm | 0.03 m | 1.77 s | not accepted |
| g4t_s150_d20 | 150 | 20 | folded (-215) | 4/5 | 49 mm | 0.26 m | 1.78 s | accepted (trunk folded) |
| g4t_s15_d20 | 15 | 20 | folded (-215) | 5/2 | -6 mm | -0.03 m | 1.38 s | not accepted (measurement, foot clearance) |
| g4t_s500_d20 | 500 | 20 | held (-10) | 5/4 | 33 mm | 0.13 m | 1.77 s | not accepted (movement only) |
Reading: the tether sets the travel. With both spring and damper soft the trunk rule cannot hold the trunk (it folds,
as in batch A). With the spring at 500 N per m and the damper at 20 the trunk holds and the model travels 0.13 m in 16 s,
failing only the movement gate.

## 27. Trunk tilt targets and the lift taken off (RUN 04:02 to 04:05, `combo\record1.json`; last batch before Ben stopped tests)
Tether 500 N per m and 20 N per m per s. Ben: the tilt should be about 6 deg, not 10. The human reference files that
hold pelvis tilt are not on this machine (staging folder removed, thumb drive absent), so the target is Ben's value.
| Trial | Rule target | Torso forward | Pelvis tilt (mean) | Lift | Swings r/l | Step | Travel | Cycle | Evaluator |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| g4r_t6 | -6 | 2 | 4.0 | 35 % | 5/0 | 29 mm | 0.09 m | 1.77 s | not accepted (five gates) |
| g4r_t8 | -8 | 5 | 3.2 | 35 % | 5/0 | 28 mm | 0.09 m | 1.77 s | not accepted (five gates) |
| g4r_t10 | -10 | 9 | 1.5 | 35 % | 4/2 | 9 mm | 0.14 m | 1.36 s | not accepted |
| g4r_t8_lift20 | -8 | 4 | | 20 % | 1/1 | 81 mm | 0.08 m | 5.22 s | not accepted (five gates) |
| g4r_t8_lift10 | -8 | 4 | | 10 % | 5/2 | 75 mm | 0.16 m | 1.31 s | not accepted (measurement, foot clearance) |
| g4r_t8_lift0 | -8 | 3 | | 0 % | 5/4 | 26 mm | 0.15 m | 1.21 s | not accepted (measurement only) |
Reading: with the trunk rule target at -8 deg the torso stands 3 to 5 deg forward (Ben's "about 6"). With the lift under
the torso removed entirely (explicit support 0 N) the model completes five right and four left swings and travels
0.15 m in 16 s, failing only the measurement gate. That is the farthest the harness has come off in this campaign: no
lift, tether 500 N per m and 20 N per m per s, pelvis still held by the rig's vertical, lateral, and rotational springs,
trunk held by the trunk-angle rule. The rungs are not monotonic (lift 20 % and 10 % step worse than 0 %). GIF:
`results\walk_no_lift.gif` (trial g4r_t8_lift0, 2 to 12 s, side and front view).

## 28. Deliverables, corrections, and what was not done
- Dissertation (Ben, 04:00: no more tests; save the results; write): combined Chapter 6 cleaned; Y7 draft's foot-placement
  material ported; Appendix D section `sec:app_combined_design` added with two tables and three figures; build z22.
- Figures: `results\app_combined_overlay.(png,pdf)`, `app_combined_neural_air`, `app_combined_neural_ground`; GIF
  `results\walk_no_lift.gif`. Results copied to the repository: `Code\MuJoCo_SNS\spinal\reports_20261211\`.
- Correction to section 22: `tr_lumbar1` raised the stage restraint from 0.05 to 1.0, but that restraint acts on the
  side-bending and rotation springs of the trunk and on pelvis and hip out-of-plane joints, not on the fore-aft trunk
  joint (physical_eval.py restricts those coordinates only). That trial could not affect the fold; the fore-aft joint
  has no spring at any setting (section 24).
- Not run: FSA on the combined model (not modified, not run); a contact-gain search (eight wiring trials showed the step
  does not depend on the contact or type-Ib wiring); any trial without the tether; a trial with the trunk held by a
  neural pathway instead of the trunk-angle rule; the BPA method with the fitted network on the CAD robot (Codex's Y7
  draft carries its own foot-placement result, ported unverified).
