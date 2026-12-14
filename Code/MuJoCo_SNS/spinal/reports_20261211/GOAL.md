# GOAL: combined BiW2Lvar+ model, strength and phase calculations, four stages, harness weaning

Started 2026-12-11 on Ben's instruction: "update your biw2lvar+ model with useful information from
them and combine what's good from your model and what's good from theirs. With this new combined model
run the FSA and PRC calces, do stages 1 through 4 and report the results to me. See how far you can
ween the harness off of supporting the model."

## What is being built
- Base: my fitted BiW2Lvar+ network (1,033 cells, `D:\temp\queue_20261210\connected_true\cs_all_010.json`).
- From Codex (`D:\temp\biw2l_lumbar_campaign_dec10`): the lumbar controller inside the neurons, the four-stage
  protocol, torso attachment of the lift, the lumbar strength calculation and the phase-response assay.
- From Deng 2022 (Biomechanics 7(4):226, section 3.2): lead or lag is designed with the pattern pair's own
  rhythm (mutual inhibition) and the strength of the rhythm-to-pattern synapse. Applied to the knee pair
  (lead, so the knee extends before landing) and the hip pair (lag, so hip flexion lasts into late swing).
- From my 10 Dec measurements: the tether spring AND damper, the reference landing pose (hip 27 to 33 deg
  flexed, knee 0 to 12 deg flexed), reference step length 0.66 m, stride 1.33 m at 0.75 m/s.

## Items and stop rules
1. Replay Codex's four stages and the torso-lift trial on the combined driver. Stop when the four stage
   numbers match theirs (five right and four left onsets, 36.4 % support, 10.33 and 14.51 deg trunk).
2. Phase calculation (Deng 2022 form): rhythm-to-pattern synapse and pattern mutual-inhibition sweep on the
   isolated knee and hip pairs; choose the lead and lag. Then the coupled check: when the vasti activate
   relative to foot landing.
3. Strength calculation: lumbar part as Codex's (2 N m bend, 1 N m axial); leg part solved for the knee
   extension and hip flexion moments that bring the landing pose to the reference.
4. Stages 1 to 4 with the designed network.
5. Retune under the soft tether (spring 15 N per m, damper 20 N per m per s): accepted travel per stride
   toward 1.3 m, step length toward 0.66 m, landing pose toward the reference. Minimum 60 trials per round.
6. Weaning ladder from the accepted trial: lift 35 % -> 0, tether -> 0, vertical spring -> 0, lateral lock ->
   soft, pelvis rotation springs down, guides down, external trunk rule -> 0. One rung at a time; record the
   last rung that still passes.
7. Report with a RUN / NOT RUN line per item.

Stop the whole campaign if Ben says stop. Results go to CHECKPOINT.md and TABLES.txt in this folder as they land.

## Status
- 09:30 driver built (`combo\combo_run.py`, from Codex's stage driver without changing their file).
