# Spiking verification record

Machine: easteregg2. Raw results are stored under `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking`. No manuscript edits.

## Current measured checkpoint

The frozen combined controller has 704 actual spiking cells and 80 graded cells, passes both air conditions and 10/10 alternating unloaded ground steps, reproduces its full trajectory/events exactly, and passes 8/8 bounded central/recruitment perturbations with fixed sensory encoding. That earlier robust benchmark uses 45.93% BW net assistance. A subsequent CoM-constrained starting pose reduces this to 42.25% BW (fresh exact, not yet basin-tested); the explicit pooled-physics comparator uses 42.91% BW and doubles belt-relative progression. Complete rail release still fails. These are separate recorded conditions, not a completed support-weaning curriculum. Source, scope, and parity: COMBINED_SPIKING_CHECKPOINT.json.

## Scope

The campaign includes sensory-only spiking hybrids and a separately verified adaptive central-spiking variant. The latest central reset-margin candidate, its 16/16 bounded perturbation checks, and the negative support-height tests are recorded below and in CENTRAL_RESET_REST_CHECKPOINT.json.

In the sensory-only branch, W2L replaces 16 input-only II/contact channels with 512 actual threshold/reset/refractory LIF cells; 92 source cells, including RG, PF, and MN, remain graded. Gait2392 replaces 292 pure-input sensory channels with 4672 LIF cells; 741 cells of its 1033-channel source circuit remain graded. These sensory-only results do not establish a spiking central controller; the separate central variant has its own calibration and validation.

## W2L measured checks

Graded and sensory-spiking cases both pass 9 left/8 right qualified unloaded, whole-foot-clear swings and 100% alternation, with 40.50% and 40.44% BW mean net assistance. Knees remain within the positive-flexion guard. Source passive guides and rails remain present. The graded external-output comparator reproduces the previous saved trajectory exactly.

The fresh hybrid repeat is byte-identical across trajectory arrays and the actual spike-count/membrane traces. All 16 spiking populations emitted events. Eight bounded trials independently perturb the four saved neural gains and four encoder parameters by up to +/-1%; all eight pass 9/8 swings and 100% alternation. Exact factors are preserved in each result and CAMPAIGN_SUMMARY.json. This is not a whole-network or physical-parameter basin test.

A matched diagnostic disconnects exactly the outgoing conductances of the 12 new homonymous II and four contact populations, after recruitment calibration. Other original phase-II, Ia, Ib, and central pathways remain. It still passes 9/8 at 40.80% BW net assistance. Therefore this condition establishes compatibility with spiking sensory encoding, not necessity of those particular feedback pathways.

Measured warmed-loop times for 10 simulated seconds are 4.153 s graded and 5.084 s hybrid (2.41 and 1.97 times real time). Model loading, JIT warm-up, saving, and rendering are outside those timers. These are individual run timings, not a controlled multi-repeat speed benchmark.

## Existing Simulink reflex

The original graded and spiking knee-reflex demos run with unchanged mechanics. The canonical library lacked its existing spiking extension, so an isolated external library snapshot received the three additive blocks. Source .slx files remain unchanged. Settled knee means are 43.45 and 44.37 degrees; both are finite and knee-positive. The measured Ia_ext channel fires 95 Hz. The measured baseline Ib_ext channel is silent; flexor sensory channels were not logged. A separately labelled +3 nA current clamp at 2.0-2.1 s produces 14 actual Ib_ext spikes. This verifies a neural-current pathway, not a mechanical-load perturbation.

## Gait2392 corrected-pose transfer

The matched fresh graded comparator reproduces the corrected saved checkpoint byte-identically across full kinematics, controls, contacts, and neural traces. An initial graded diagnostic selected its environment after imports; it is preserved but excluded from the matched comparison. The driver now sets environment and thread selection before scientific imports.

Matched graded and sensory-spiking cases pass 5/4 and 5/5 mesh-cleared swings, respectively. All original motion, contact, frontal-plane, whole-foot mesh-clearance, and knee guards remain. The fresh hybrid repeat is byte-identical. Only 211 of 292 constructed spiking populations emit events in this condition. Source timing, PF, MN, mechanics, fitted weights, shared force law, pose, and support are retained.

Actual upward and downward support components, and their net, are computed over 5-13 s in CAMPAIGN_SUMMARY.json. Configured support alone is not total measured assistance. Complete 16 s evaluations take roughly 43-50 s including construction and standing-force initialization; they are slower than real time. Do not transfer the W2L speed claim to this complete Gait pipeline.

## Reproduction and media

Python: `D:\Anaconda\envs\myo\python.exe`.
Code package: `D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\virtual_walker_20261031`.

- W2L fresh repeat: `run_spiking_w2l.py --case hybrid --tag repeat_NEW`.
- W2L bounded basin: `run_spiking_w2l.py --case hybrid --tag basin_NEW --basin-seeds 8`.
- Sensory-output ablation: `run_spiking_w2l.py --case hybrid --tag ablation_NEW --ablate-sensory-outputs`.
- Gait repeat: `run_spiking_gait.py --mode hybrid --tag repeat_NEW`; graded counterpart uses `--mode graded`.
- MATLAB wrappers: `verify_existing_spiking_reflex.m` and `verify_spiking_reflex_pulse.m`; both use the external library snapshot.
- Diagnostic plot: `W2L_SPIKING_CHECK.png`.
- Actual hybrid replay: `W2L_VirtualWalker_Newer\sensory_v1_hybrid\SUPPORTED_STEPPING_REPLAY.gif`, still alongside it. It replays saved qpos and adds no simulation or model changes.

Use a new tag for each distinct experiment. Source hashes and parameters are recorded with each result. Canonical source models remain unchanged.

## Central-spiking feasibility

Separate neural-only trials replace the 12 RG/PF Ca cells with 192 actual Ca/LIF cells; 96 other cells remain graded, including the source Ca-bearing Renshaw cells. This is distinct from the passing sensory hybrid. The first 64-trial Rustuna probe fails its neural rhythm gate: a few startup spikes occur in some candidates, but no sustained source-matched bursts. Its threshold range is above much of the source's low-amplitude operating regime. No mechanical trial is promoted from that failure. Subsequent source-voltage-informed probes must pass cadence, bilateral phase, PF phase, and MN-waveform checks before air/ground coupling.

No independent walking, full physical curriculum, or metabolic optimization claim is made.

## Current central-spiking checkpoint (supersedes the preliminary feasibility status)

The adaptive Ca/LIF RG/PF variant has 192 actual spiking cells and 96 remaining graded cells. Direct threshold/reset variants failed; explicit spike-triggered adaptation recovered cadence, then freezing RG and fitting three shared PF intrinsic parameters recovered all PF phases. A shared PF-to-MN output fit targets the graded reference waveform. The persistent runtime matches the fitted neural integrator exactly, including spike counts.

The same configuration passes deafferented and feedback-on air (9/9 cycles), then supported ground (9/10 qualified swings, 100% alternation). Knee minima are 2.424/2.529 degrees. Ground10s takes5.60s warmed, or1.79 times real time. Mean net support is44.49%BW; upward/downward components are in CENTRAL_CHECKPOINT.json. Belt-relative progression is+0.392m while world-root displacement is-0.552m: this is supported treadmill stepping.

The fresh ground trajectory and actual spike traces are byte-identical. The15-scalar +/-1% basin passes7/8; the failed seed also latches in deafferented air, so its failure precedes contact or ground feedback. The nominal winner remains unchanged while its intrinsic excitability/reset margin is investigated. No claim of8/8 robustness.

Exact hashes, parameters, paths, gates, and parity: CENTRAL_CHECKPOINT.json. Replay and two-cycle neural/mechanical plot: W2L_VirtualWalker_Newer/central_spiking_ground_v1/.

## Additional syn6 sensory-spiking standing transfer

This is a different controller from the Hunt checkpoint. The calibrated794-channel syn6 controller passes standing after replacing280 pure-input sensory channels with4480 LIF cells;514 source cells remain graded. Only93 populations emit events in this condition. Foot load is99.53%BW, upward rig force0.483%, downward0.092%, net0.391%. Frontal and knee guards pass; the physical stabilizing rig remains, so this is not harness-free balance. The fresh repeat is preserved alongside the matched graded reference in syn6_standing.

## Verified central-spiking reset-margin candidate

A separately saved candidate changes only the four RG population reset potentials to -60 mV, while retaining the PF reset, all other learned parameters, and the inherited recruitment gains. The original winner and its 7/8 counterexample remain unchanged. The new candidate passes nominal deafferented air, feedback-on air, and ground with identical neural parameters. Ground gives 10/10 qualified swings and 100% alternation. Its fresh ground trajectory and actual spike traces are byte-identical.

All 16/16 bounded perturbations pass: the original eight seeds and eight held-out seeds, with all 16 central/recruitment scalars independently perturbed by up to +/-1%. This is a measured local basin, not a guarantee against broader perturbations. Nominal net assistance is 46.02% BW and belt-relative progression is +0.397 m.

Lowering the passive rails by another 5, 10, and 15 mm preserves the strict stepping gate, but measured net assistance rises to 49.84%, 52.68%, and 54.86% BW. Therefore these geometric changes do not demonstrate reduced weight support. They are retained as negative weaning results; no neural parameters or acceptance criteria changed.

Exact configuration hash, air/ground gates, fresh-array parity, seeds, support signs, rail offsets, and a complete reproduction command: `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\CENTRAL_RESET_REST_CHECKPOINT.json`. Configuration: `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\CENTRAL_RESET_REST_CANDIDATE.json`.

## Coupled central-spiking calculation speed check

A matched 2 s supported-body run takes 1.423 s with compiled neural/Hill calculations versus 27.729 s with the same equations executed in scalar Python: 19.48 times faster. MuJoCo physics, source parameters, preallocation, and logging are identical; model construction, JIT warm-up, saving, and rendering are excluded. This is one pair, not a repeated timing benchmark, and is not a comparison with dense SNS-Toolbox or AnimatLab. Full array differences and event parity are saved in `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\CENTRAL_TIMING.json`. The 2 s timing duration does not satisfy the longer stepping test by itself.

## Frozen sensory-spiking transfer to declared virtual BPAs

The matched current graded syn6 controller passes 8 s standing with the declared virtual BPA pressure layer. The frozen sensory-spiking counterpart fails the actuator-domain guard: left vastus medialis exceeds the pressure-supported maximum route length by 0.00694 mm at 65.87 kPa. Both use identical saved recruitment gains, the same actuator configuration, zero-pressure startup, and the unchanged rig. This is an informative failed transfer, not a standing pass or a CAD-hardware result. The actuator guard is not relaxed.

A complete encoder/backend export_state/import_state interface is now available for explicitly matched prepared-start experiments. It records LIF membranes, refractory and decoded states, currents, counts, histories, source ordering, graded voltage/Ca gates, and sparse buffers; there is no RNG. Mechanics, actuator states, and outer runner counters remain caller-owned. A 32-step nonzero-spike continuation test reproduces every state array and output byte-identically, and restoring the original state reproduces the earlier biological standing trajectory. Evidence is in syn6_standing/syn6_state_api_v1_hybrid.SPIKING.json and CAMPAIGN_SUMMARY.json.

## Combined sensory and central spiking, frozen settings

Combining the independently verified encoders and central circuit gives 704 actual spiking cells (192 adaptive RG/PF and 512 sensory LIF cells), with 80 source cells remaining graded. No additional fit is used. The same configuration passes both air gates with 10/10 cycles and supported ground with [10, 10] qualified swings and 100% alternation, at 45.93% BW net support.

A complete neural-state export/restore audit replays 32 intervals at genuine ground-state inputs, verifies every local state/history array byte-identically, then restores the original state before physics proceeds. The resulting fresh full trajectory, central spike trace, and sensory spike trace reproduce the nominal run byte-identically. The deafferented-air trajectory also matches the central-only case byte-identically, confirming that quiet sensory populations introduce no hidden drive. Full scope, air gates, force components, and exact parity checks: `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\COMBINED_SPIKING_CHECKPOINT.json`. Reproduce with the reset-rest configuration and `--sensory-spiking`; `--audit-state` enables the continuation audit.

## Stance-load diagnosis and ankle-only recruitment test

The combined baseline ankle muscles produce only about 0.1–1 N stance force, although their route force-length factors are near one. Motor cells rest at -100 mV; the ankle/knee actuator sigmoid midpoint is -50 mV, compared with -70 mV at the hip. The current ankle motor voltages therefore recruit little active force. Actual source connections contain no direct PF-IN-to-ankle-MN pathways; a missing reciprocal phase swap was checked and ruled out.

Three bounded mirrored ankle PF-to-MN multipliers (1.5, 2, 3) retain both air gates and actual alternating ground steps. Actual stance plantarflexor force increases to roughly 30, 108, and 274 N, confirming real recruitment. However, net support rises to 46.63%, 48.50%, and 54.92% BW versus 45.93% baseline. Both feet below 2.5% BW load increases from about 3% to 12% of samples; at multiplier 3, both whole feet clear the floor for about 5%. These results are consistent with poorly timed push-off and do not establish that strength alone limits support weaning. None is promoted.

The lower-rail case also tilts the pelvis farther backward (about 5.5 degrees mean versus 2.4 in the combined baseline) and reduces stance foot loading. Exact per-leg forces, source MN mappings, quasistatic force-capacity estimates, actual tendon-Jacobian torques, work, and explicit load/clearance thresholds are in STANCE_LOAD_DIAGNOSIS.json beside each trajectory. Summary: `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\ANKLE_RECRUITMENT_PROBE.json`.

## Controlled horizontal-rail release and existing-II feedback tests

The frozen combined controller is released from horizontal-rail contact at 2.00 and 2.45 s, retaining the physical guides. Before release, full q/neural/force/root arrays match the assisted baseline byte-identically. Rail force becomes exactly zero. Both cases lose upright support within about 0.7 s (stops at 2.694 and 3.206 s). Posterior pitch increases before the stance knee collapses: at 2.4 s in the first case, the knee remains near 3 degrees and the stance foot carries about 434 N, while posterior pitch has reached about 19 degrees. This implicates whole-body attitude/load-transfer control rather than merely insufficient knee force. Later guide/post contact also creates a downward transient; its signed forces are retained.

Increasing only the existing bilateral homonymous hip-flexor II-to-MN conductances by 5, 10, or 20 (0.025, 0.05, 0.1 microSiemens) preserves both air gates but does not rescue release; stopping times are 2.744, 2.710, and 2.686 s. No new neurons, allocator, joint limits, or mechanical changes are introduced. This axis is not promoted or swept further. Exact targets/signs, release phases, prefix parity, signed force components, and failures are in `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\RAIL_RELEASE_DIAGNOSIS.json`.

## CoM-constrained physical initialization

The earlier near-flat IK pose placed whole-body CoM about 69 mm behind even the generous full foot footprint. It corrected foot orientation but did not make unsupported static balance possible. A source-ROM-respecting standing-home optimization now places CoM 20 mm inside the standing support hull and passes static muscle/contact equilibrium with zero guide/rail reaction. Existing toe springs and contact edge geometry are retained; forcing all toe/sole vertices flat created artificial spring preload and was rejected. Initial knees are 6.10 degrees, ankle dorsiflexion 2.5 degrees, and pelvis pitch 6.76 degrees anterior. Static tensions are feasibility diagnostics only and are never applied to the SNS.

From this saved pose, the unchanged combined controller passes both air gates and 9/9 alternating ground swings at 42.25% BW net assistance. The fixed-air condition explicitly preserves the same pelvis orientation. Fresh full trajectory and saved central/sensory spike traces are byte-identical. The matched graded counterpart passes 8/8 at 36.18% BW; the spiking variant is not superior on support. Immediate horizontal-rail release lasts 1.836 s before falling; delayed release at 2.0 s fails at 2.788 s. These remain failed balance tests, not successful unassisted walking. Pose, static feasibility, full commands/parameters, and parity: `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\COM_HOME_CHECKPOINT.json`.

## Explicit inherited-physics symmetry comparator

Functionally mapped hip actuator sigmoids differ across the source sides despite mirrored learned weights: B is 1000/1500 N and C is 100/200 per volt, reversed for the other antagonist. Legacy hip-extensor force-to-Ib conversion is 2.963 versus 13.842 pA/N. An explicit opt-in comparator assigns equal arithmetic means (B=1250 N, C=150 per volt, legacy Ib=8.4025 pA/N). Every other actuator field already matches by function. Geometry, masses, passive springs, learned neural parameters, and the new geometry-normalized II converters remain unchanged. The source export and original passing cases are preserved.

The comparator passes both air gates and 10/10 alternating supported swings at 42.91% BW net assistance, with +0.504 m progression relative to the moving belt over 10 s. Fresh full kinematics and saved spike traces repeat exactly. Deafferented knee ranges become 7.40/7.08 degrees, compared with 6.69/8.11 degrees under the inherited law at the same pose. Immediate rail release still falls at 2.150 s; delayed release at 2.0 s falls at 2.776 s. Pooling does not solve balance and is not promoted as identified hardware physics. Exact source fields, route/MN identities, original and pooled arrays, physical flags, gates, and parity: `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\POOLED_PHYSICS_CHECKPOINT.json`.

## Separately prepared virtual-BPA comparison

The BPA experiment owner subsequently used the verified encoder state API for explicitly prepared starts. Its authoritative record is `D:\Users\Ben Bolen\NeuroCampaign_20261031\gait_bpa\prepared_spiking\PREPARED_ENCODER_COMPARISON.json`. The 8 study seconds include 0.6 s pinned preparation and 7.4 s subsequent motion. Prepared nominal sensory-spiking/BPA standing and fresh repeats pass. A withheld slower/weaker/memory actuator condition passes with live neural feedback, while nominal sensory replay fails the declared actuator-domain guard; all 51 declared release-state fields match within each live/replay pair. Biological and BPA models naturally have different preparation states and are not claimed identical across actuator types. The earlier cold-start failure remains valid and is not overwritten. This is a sensory-spiking Gait2392/virtual-BPA model with a stabilizing rig and declared assumed dimensions, not mounted CAD hardware or fully spiking central control.

## Bounded hip-extensor recruitment diagnosis

Two mirrored PF-to-hip-extensor MN multipliers, 0.7 and 0.5, preserve both air gates and alternating supported steps but increase net support from 42.91% BW to 49.86% and 63.17%. Mean hip-extensor stance tensions fall from about 200 N to 148 N and 38 N, and mean pelvis pitch changes from 3.91 degrees posterior to 0.33 and 1.57 degrees anterior. Belt-relative forward progression is lost. Rail releases still fall at 2.762 and 2.810 s, compared with 2.776 s baseline. Thus posture looks more upright while stance/propulsion weaken; neither candidate is promoted. The default-one optional hook repeats the original full kinematic and central/sensory spike arrays byte-exactly. Exact changed edges, air gates, force/work budgets, release outcomes: `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\HIP_EXTENSOR_RECRUITMENT_CHECKPOINT.json`.

## New-home pooled-physics robustness

The unchanged nominal combined spiking controller now has 8/8 passing new-home supported closed-loop perturbations (seeds 100041–100048, ±1% on the same 16 learned central/recruitment scalars; sensory encoding and physical parameters fixed). All eight retain forward belt-relative progression, 0.367–0.519 m in 10 s, and flexed knees (minimum 2.15 degrees). Net support spans 41.04–43.63% BW. This is a separate physical condition from the older-pose basin. Fresh numerical arrays and saved central/sensory events match exactly. Static feasibility has additionally been rechecked over −100 to 0 mV motor command range for both original and pooled laws; both remain feasible with the same saved pose. The nominal 10 s trial takes 6.496 s warmed simulation time (1.54 times real time), excluding loading/JIT/saving/rendering. Complete rail removal still fails; no independent-walking claim.

## Body-balance and timing continuation

The continuing separate record is `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\BALANCE_PATHWAY_RECORD.md`, with exact cases and held-out checks in `BALANCE_CHECKPOINT.json`. Two explicit neural task-feedback studies and whole-neural-clock comparisons do not pass rail release. With all learned settings frozen, the explicit0.2m/s belt condition gives10/9 qualified swings,36.48%BW net assistance, fresh saved-array parity, and8/8 held-out ±1%16-scalar checks. This is an environment-condition improvement, not neural retraining or support-rig removal. Original0.1m/s source results remain preserved. The new replay and still are beside `W2L_VirtualWalker_Newer/pace_0p2_supported10_v1/trajectory.npz`; rendering replays the actual saved poses without integration.

## Source motor-output fitting

Separate source-mechanics fitting record: `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\motor_output_fit_v1\MOTOR_OUTPUT_RECORD.md`; exact cases/checks: `MOTOR_OUTPUT_CHECKPOINT.json` beside it. An8-trial Rustuna knee-output fit found a nominal34.39%BW candidate with exact fresh physical/spike/state replay, but only7/8 scalar checks pass. A matched17-scalar baseline control passes the failed seed, while candidate air gates pass; the weakness is grounded load transfer. No output candidate is promoted and no release progression follows the failed robustness gate. The verified0.2m/s baseline remains preferred. All actual motor-pool chemical signs, source sigmoid operating points, tension, torque, and work budgets are recorded.

## Phase/load termination timing audit

`D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\load_termination_v1\CHECKPOINT.json` and EXPERIMENT_RECORD.md beside it preserve an explicit736-spiking/80-graded prototype, source-current/state/zero-path checks, and interrupted2-of8-point fit. Timing falsifies its intended mechanism in the robust baseline:16/18 target legs are already unloaded at the qualified cue; last PF-extensor spikes precede it by~214/200ms. Earlier ipsilateral acceptance also finds flexor output already quiet. No candidate promoted and no validation-seed results claimed. The accidental nominal2/absolute2 gain-ceiling error was corrected with2.05 headroom and its rejected training condition rechecked safely; physical/current guards remain unchanged. TIMING_AUDIT.png/.pdf shows the measured sequence.

## Symmetric stance primitive and measured-wrench checkpoint

Offline symmetric functional stance is mechanically feasible at100%BW, including a2s preloaded constant-voltage check without apparatus contacts; cold startup fails. New phase/load-qualified spiking stance recruitment passes air and several true ground-step cases, but no dose improves the preserved36.475%BW baseline. No promotion. Validated measured-wrench reconstruction shows17of24inspected gait phases require changed motion/contact placement or support;14loaded cases need CoP28–163mm posterior to current contact. Details: `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\stance_primitive_v1\EXPERIMENT_RECORD.md`; machine easteregg2. Original704+80baseline remains untouched.

## Hip-II pre-contact primitive and actual-load gate

Detailed record: `D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\stance_primitive_v1\EXPERIMENT_RECORD.md`. Source/action/current and exact force replay verified. Additional spiking PF recruitment works in air, and actual-load gating quiets it in stance without changing the same air arrays. Ground support/foot placement do not improve materially; no candidate promotion or further generic strength sweep. Original704-spiking/80-graded36.475%BW baseline with fresh8/8 evidence remains preferred. All new raw cases/configurations stay in this external experiment folder.


## Editable live704/80baseline schematic and four-cycle figure

No new simulation or fitting. Source-audited exports: D:\GitHub\Bipedal_Robot\Neuromechanical_Models\Mujoco_SNS_models\W2L_704_80_baseline\README.md.4RG+8PFpopulations×16=192centralspiking cells;12II+4contactpopulations×32=512sensoryspiking cells;80graded cells.108logical channels/216chemical pathways;784actual membranes. Exact compiled fields and12saved output-gain edits crosschecked. Actual editor specOf serialization preserves gains/tags across128nested drawing contexts; GUI/localStorage/source models untouched. Publication vectors and actual live run four-cycle plot3.842–7.488s are SVG/PDF/PNG; PDF font operators verify minimum10pt at5.66–6.41inch page widths. No motor-wave replay used. One inherited right-side RE duplicateLlabel is explicitly aliased for display only, with originalGUID/label preserved. Full precision and physical units remain in graph ledger/CSV/editor tags. Phase search remains blocked and no background numerical job remains.
