# Spiking controller comparison handoff

Start with [SUMMARY.md](SUMMARY.md) for the results, tuning objective, acceptance criteria, and limitations. [CHECKPOINT.md](CHECKPOINT.md) records the individual runs and fresh-process checks. Use the local working tree on **easteregg2**. The raw recordings and animations are under `D:\temp` on that machine.

## Which comparison to use

The current pair is the **606-cell Gait2392 Stage 4 controller** and its **1 ns spike-timing copy**. Both produced 10 right and 10 left loading cycles over 2–16 s, and 10 right and 7 left during the 2–13 s constant-command interval. The separate **410-cell B4** test ran the neural network under constant drive with no mechanical system attached. Both versions gave 0.39922449 s. Both nominal comparisons repeated exactly. None of the eight nearby settings met all the ground criteria. The older Table D7 controller and the earlier 9/6 spike-count copy are documented in the summary.

| What zcode needs | Where to find it |
|---|---|
| Original graded Stage 4 controller, parameters, and full recording | [Graded study](../physics_fidelity/harness_sensitivity/pareto_reference/README.md) · [Selected parameters](../physics_fidelity/harness_sensitivity/pareto_reference/selected/best_angle_at_three_pp.json) · [Verified original 16 s recording](D:/temp/dissertation_pareto_stance/final_validation/early_bracket26/nominal_16s/full.npz) |
| Spiking Stage 4 recording and results | [Nominal run and repeat](D:/temp/spiking_controller_pairs_20261207/bilateral_match/time1ns) · [Graded versus spiking metrics](D:/temp/spiking_controller_pairs_20261207/bilateral_match/time1ns/comparison.json) · [All eight perturbations](D:/temp/spiking_controller_pairs_20261207/bilateral_match/sensitivity.json) |
| B4 neural recordings | [Original graded data](D:/temp/spiking_controller_pairs_20261207/rhythm/first/graded) · [Spiking data](D:/temp/spiking_controller_pairs_20261207/bilateral_match/time1ns/rhythm/first/spiking) · [Paired metrics and repeat](D:/temp/spiking_controller_pairs_20261207/bilateral_match/time1ns/rhythm/comparison.json) |
| Why the earlier copy got 9/6 | [Spike-count trial](D:/temp/spiking_controller_pairs_20261207/ground_followup/bilateral/comparison.json) · [Single-reset intervention](D:/temp/spiking_controller_pairs_20261207/bilateral_match/reset_test.json) |
| Controller and comparison code | [RG/PF wrapper](../virtual_walker_20261031/gait_central_spiking.py) · [Axons and spike receiver](../virtual_walker_20261031/gait_spiking_axon.py) · [Stage 4 runner](bilateral_reference.py) · [B4, suspended, and historical D7 runner](run_trial.py) · [Ground criteria](bilateral_diagnosis.py) · [Other scoring and repeat checks](score.py) |
| Animations and their sources | [Stage 4 side by side](D:/temp/spiking_controller_pairs_20261207/bilateral_match/media/stage4_bilateral.gif) · [B4 graded and decoded output](D:/temp/spiking_controller_pairs_20261207/bilateral_match/media/b4_constant_drive.gif) · [B4 individual RG and PF spikes](D:/temp/spiking_controller_pairs_20261207/bilateral_match/media/b4_rg_pf_spikes.gif) · [Pose and readout renderer](D:/temp/spiking_controller_pairs_20261207/bilateral_match/media/render_pair.py) · [Spike capture and raster script](D:/temp/spiking_controller_pairs_20261207/bilateral_match/media/b4_spikes.py) |
| Other comparison runs, including unsuccessful settings | [December run archive](D:/temp/spiking_controller_pairs_20261207) |

## Earlier work and operating instructions

The [nonspiking W2L, W2Lvar, s3k, and syn6 worked example](<C:/Users/Ben Bolen/Dissertation_Handoff/Advisor_Scoring/Dec03_Independent_Draft/W2L_functional_subnetwork_worked_example.pdf>) derives local transfer functions and feedback stability, then fits right RG period and PF onset in the three Gait2392 families. The [editable TeX and figures](<C:/Users/Ben Bolen/Dissertation_Handoff/Advisor_Scoring/Dec03_Independent_Draft/W2L_functional_subnetwork_worked_example_source.zip>) reproduce the tutorial. The [solver handoff and reproduction commands](<C:/Users/Ben Bolen/Dissertation_Handoff/Advisor_Scoring/Dec03_Independent_Draft/W2L_solver/CHECKPOINT.md>) point to the scripts, recordings, and fresh-process checks on easteregg2.

Read the [root AGENTS.md](../../../../AGENTS.md) and the [November 24 stopping-point summary](D:/temp/zcode_dissertation_review/session_20261122/spiking_v4/SUMMARY.md). The October mirror has its own [plan](../SPIKING_MIRROR_PLAN.md), [builder](../build_network_spiking.py), and [calibration](../calibrate_spiking.py). The November mechanism is described in the [FSA design record](../fsa_design_20261101/SPIKING_DESIGN_RECORD.md). The [SNS-Toolbox skill](<C:/Users/Ben Bolen/.agents/skills/sns-toolbox/SKILL.md>) gives the tutorial and FSA background.

For new simulation work, run `hostname` first and use `D:\Anaconda\envs\myo\python.exe` on easteregg2, MuJoCo 2.3.7, and the 2 ms step. Reuse the saved results. State the stop condition and per-run and total cost before a run longer than a minute, save each completed run, update the checkpoint, and verify a tuned result in a fresh process. Leave commits and pushes to Ben. Keep the dissertation Final tree and hardware ports untouched.

The worked example now gives the full W2L circuit equivalent on pages 4 and 11, with the W2Lvar, s3k, and syn6 equivalents on page 18. Pages 23–24 test each timing fit on the supported Gait2392 model against the measured bilateral reference. The [ground-test checkpoint and solver commands](<C:/Users/Ben Bolen/Dissertation_Handoff/Advisor_Scoring/Dec03_Independent_Draft/W2L_solver/GROUND_CHECKPOINT.md>) lead to all 35 ground recordings and the final neural checks. The [PDF review record](<C:/Users/Ben Bolen/Dissertation_Handoff/Advisor_Scoring/Dec03_Independent_Draft/W2L_solver/PDF_REVIEW.md>) maps the annotations to the revised pages.

## Where the cited models spike

The session’s matched controller keeps graded RG and PF membrane dynamics and transmits their output through spiking axons. The following sources distinguish that arrangement from spiking motor output and from rhythm generation within spiking populations.

| Source | What to look at |
|---|---|
| Micklem et al. (2026), Muscle Mutt | Section II.B and Figure 2 show graded RG/PF circuits and a separate pair of spiking output neurons per joint for the artificial-muscle valves. Lutz describes the graded motoneuron driving the spiking output neuron. [Micklem in AARL Zotero](https://www.zotero.org/groups/735051/items/E7GTKDNQ) · [Lutz (2025), §4.2.1](https://pdxscholar.library.pdx.edu/open_access_etds/6989/) |
| Deng et al. (2019) | The two-layer rat walking controller that Micklem adapted uses graded neurons in both RG and PF to represent population activity. [Section 2.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6477610/) |
| Rybak et al. (2006) | Both RG and PF contain spiking neurons. Figure 2 shows population firing rates, and Figure 3 shows a single RG neuron’s membrane trajectory and persistent-sodium dynamics. [Model and figures](https://www.rybak-et-al.net/pdfs/jp-1.pdf#page=7) |
| Szczecinski, Quinn, and Hunt (2020) | Table 2 gives the spiking FSA design rules. Section 4 compares graded and spiking stretch-reflex pathways. Matching a recurrent RG/PF gait controller goes beyond that demonstration. [Paper](https://www.frontiersin.org/journals/neurorobotics/articles/10.3389/fnbot.2020.577804/full) · [AARL Zotero record](https://www.zotero.org/groups/735051/items/B9H7K6VP) |
