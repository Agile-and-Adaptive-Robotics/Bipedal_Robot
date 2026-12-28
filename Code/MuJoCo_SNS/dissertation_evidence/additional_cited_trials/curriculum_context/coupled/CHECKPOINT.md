# Coupled BiW2Lvar+ lumbar curriculum

The paired controller drives bending PF from the ipsilateral extensor RG (0.6 µS) and axial PF from the extensor RG on one side and flexor RG on the opposite side (0.3 µS each). Bending PF recruits the erector spinae and both obliques on the same side. Axial PF recruits the diagonal internal/external-oblique pairs. The fitted motor conductances are 0.0152824754553 and 0.0196370347837 µS, multiplied by the native signed, normalized moment-arm factor. Walking drive gates the new connections. Stage 3 turns off the rhythmic input during quiet standing. The reference is the archived `connected_true/cs_all_010` network with its fitted motor and reflex parameters.

## Trial records

Every trial has a `config.json`, `config.wiring.json`, a native evaluator result, the body trajectory, and 2 ms aligned force, active-state, neural voltage, and synaptic current records. The axis order in `config.aligned.npz` is bending, axial rotation, extension. Motor actuator and cell names are carried in the archive. Muscle moments there include passive and active actuator force. Grounded comparison trials include their assembled `model.mjb`, regional foot-contact forces, and assistance wrench. Stage 2 sensory replays add the pre-forward input vector and signed neuronal edge tables in `config.sensory.npz`.

- `paired_s1`, `paired_s2`, `paired_s3`, and `paired_s4` are the first application of the same paired controller to all four stages. Stages 1 and 2 are torso-supported in air. Stage 3 is grounded quiet standing, and Stage 4 is supported stepping. Stage 1 masks every synapse incident on an Ia inhibitory interneuron and all direct sensory pathways before numerical integration. Tonic RG bias and the one-time asymmetric initialization remain. Its audit records zero IaIN voltage and zero afferent input on 8,000 neural steps. Stage 2 restores that wiring and the body sensors.
- `paired_s3` and `paired_s4` pass the evaluator's gates. Stage 4 has five right and four left whole-foot contact onsets, mean vertical assistance of 36.96% body weight, and an independent identical replay (`paired_s4_repeat`). `paired_s4_off` retains all six muscles and the sagittal postural command and selectively removes rhythmic transfer on the added pathways. Both early air runs had five knee cycles per side and missed the 15° 3D lumbar-displacement requirement. Subsequent `air*` runs address these misses. The thresholds stay fixed.
- `pilot_*` were exploratory runs with a different motor normalization. `fsa_*` explore the extensor-only axial source and the preliminary motor gains. These are separate from the approved paired controller.
- `ground_q25_*` and `ground_q05_*` retain the original model stiffness and vary the *added* lumbar guide. The nominal full-guide total stiffness on both nonsagittal lumbar axes is 1,100 N·m/rad (300 native + 800 added). `ground_native12_*` constitute a separate mechanical sensitivity and change the inherited model stiffness as well.

Use `measure.py` for per-run summaries. It reads the native MJB joint damping and stiffness and checks measured lumbar motion, muscle moments, contacts, support, and joint excursions. Rerun drivers create separate directories and refuse to overwrite existing trials.

## Four-stage physical results

The same six RG input connections, ten lumbar motor connections, signed moment-arm factors, and motor conductances were used in the following four reference runs. The environments, postural commands, and available feedback change with the stage. Stages 1 and 2 start from the same −12° lumbar-extension coordinate and 100% torso weight support.

| Stage | Saved run | What the body did |
| --- | --- | --- |
| 1, in air with sensory input and Ia inhibitory interneurons silenced | `air1_cmdC` | Five knee cycles per side at 1.792 s per cycle. Maximum change of the 3D lumbar orientation from its starting orientation was 10.332° (limit 15°). The right and left hip ranges were 26.36° and 26.52°. |
| 2, in air with native sensory feedback restored | `air2_matchB` | Five knee cycles per side at 1.755 s per cycle. Maximum lumbar-orientation change reached 14.514°. Right and left hip ranges increased to 36.15° and 36.20°. |
| 3, grounded standing | `paired_s3` | All six muscles were available and the descending gate held the new rhythmic input at zero. The body stood for the full 8 s. A second standing configuration (`paired_stand_looser`) retained stance with 20% prescribed lift and 25% of the added hip and lumbar guidance; pelvis tilt was 4.03°, sway was 4.20 cm, and the smaller mean share of foot loading was 0.432. |
| 4, supported stepping | `ground_q05_on` | Five right and four left force-defined ground-contact onsets during 5–13 s. Mean net upward harness force was 36.41% of body weight. Lumbar lateral-bending and axial-rotation ranges were 5.85° and 0.91°. The added nonsagittal lumbar guide was reduced to 5%, leaving the inherited joint stiffness and other mechanical assistance in place. |

During Stage 1, each erector received a tonic postural input of 1.78 nA at rest and 2.08 nA during walking. Both oblique families received 1.75 nA throughout. Only the descending command determined this adjustment. The native sensory and Ia inhibitory pathways were numerically silenced after each conductance update. The maximum sensor input, IaIN membrane potential, incident conductance, and current injected directly into IaIN cells were all zero across 8,000 neural steps. Four nearby descending drives also passed, with maximum lumbar-orientation changes of 10.97–12.59°.

During Stage 2, the body supplied muscle and other native afferent inputs, and the Ia inhibitory synapses were restored. Measured bending and rotation errors and their rates also drove the directional lumbar PF inputs (18 nA/rad and 1.05 nA·s/rad, limited to 3 nA per direction). A sagittal posture rule recruited all six lumbar muscles. Its release and steady extension targets were −8° and −9°. Constant supplemental currents were 0.10 nA at each erector and 0.12 nA at each oblique. Other passing settings reached 14.47–14.78°.

The separate `air2_matchC` experiment used a −14° start and passed at 14.466°. A pulse of 1.5 nA for 80 ms was applied to the right erector Ia input, starting at 7.1 s. The homologous Ia inhibitory interneuron responded by 1.025 mV and its synaptic currents into the right internal and external oblique motor neurons changed by 0.113 and 0.115 nA. After silencing every IaIN connection, the same perturbation produced zero current at all three probed connections. The baseline and pulse runs had identical physical trajectories before the pulse in each condition. All four conditions met the air-stage gate. The measured effect supports transmission along this pathway; the trial did not establish that reciprocal inhibition was required to pass the gate.

With the Stage 4 ground guide held at 340 N·m/rad and 2.05 N·m·s/rad, multiplying *only* the axial PF-to-MN gain by four (`ground_q05_axial4`) increased the bending and axial ranges to 6.15° and 1.27°. Selectively removing the new rhythmic inputs while retaining the six muscles and the sagittal posture rule (`ground_q05_off`) yielded 4.91° and 1.00°. All three passed the native ground criteria, with five right and four left contact onsets. The larger axial gain is a separate Stage 4 tuning result.

Increasing the initial hip angle by 0.10° preserved five right and four left qualifying clearances with nominal gain and with doubled axial gain. At twice the axial gain, nominal versus perturbed lumbar range was 6.03° versus 5.99° in bending and 0.83° versus 0.81° in rotation. At four times the axial gain the perturbed body still had five right and four left loaded contact onsets, but only two left swings qualified for the clearance gate. This check supports the use of the nominal-gain result across all four stages and limits the generality of the larger axial-range result.

Changing the inherited model as well as the added guide, down to 76 N·m/rad and 2.05 N·m·s/rad, produced sustained lateral spinal bending of about −114° with the gait tests still running. The fourfold-gain condition even passed the evaluator's foot and pelvis gates in this posture. Treat every `ground_native12_*` run as a collapsed-model sensitivity. The torso posture must be checked independently of ground-contact and pelvis gates.

At the intermediate stiffness of 190 N·m/rad (150 inherited + 40 added), the matched `ground_native50_axial4_on` and `_off` runs both remained near neutral and reached five right and four left loaded contacts. With rhythmic transfer on and off, respectively, mean lateral bend was −1.81° and −1.46°, bending range was 12.89° and 9.68°, axial-rotation range was 2.68° and 1.58°, and vertical assistance was 36.67% and 36.02% of body weight. This pair shows measurable movement contributed by the lumbar phase pathways under the modified body mechanics.

At 250 N·m/rad, turning on the new transfer increased the lateral range from 13.26° to 23.49° and reduced axial range from 2.13° to 1.94°. Although each configuration still had five right and four left contact onsets, only the phase-off case met the foot-clearance test. The dependence on inherited stiffness was nonlinear.

## Reproduction and measured controls

Use the `myo` interpreter and the saved configuration from the named source. These commands read the corresponding original configuration and produce a fresh result under the new final argument.

```powershell
$p='D:/Anaconda/envs/myo/python.exe'
$r='D:/temp/biw2l_lumbar_campaign_dec10/coupled/reproduce.py'
& $p $r air1_cmdC                 replay_stage1
& $p $r air2_matchB               replay_stage2
& $p $r paired_s3                 replay_stage3
& $p $r ground_q05_on             replay_stage4_shared_gains
& $p $r ground_q05_axial4         replay_stage4_axial_gain
```

`final_verification.json` identifies source-config and runner hashes, exact replay comparisons, stage measurements, and the measured signed currents and voltages from the four-arm Ia pulse test. `trial_scores.csv` lists every completed physical condition, including failed configurations and earlier topologies. The physical state, neural voltages, currents, and assembled mechanics for each run can be read directly in its folder. The ground walking conditions listed here use the archived pelvic support attachment. Torso-attachment transfer trials are evaluated separately under `../independent/support_transfer`.

Fresh-worker replays of all four primary trials were identical on all 14 numeric physical and neural arrays. A +0.10° initial lumbar-angle perturbation in Stage 1 still passed with a 10.54° maximum lumbar-orientation change. A separate Stage 2 tuning comparison and the fourfold axial Stage 4 condition also reproduced exactly.

All eight Stage 4 controller gain perturbations retained five right and four left force-defined contacts and qualifying whole-foot swings. The bending PF-to-MN scale, axial PF-to-MN scale, and RG-to-lumbar-PF scale were changed by −1% and +1% individually, then all three were changed together. Across the eight runs, measured vertical assistance was 36.396–36.461% of body weight, lumbar bending range was 5.832–5.877°, and rotation range was 0.871–0.906°. Every assembled body matched the reference MJB byte-for-byte. `gain_basin.csv` contains all eight conditions, including measured ranges, support, and strict pass/fail criteria.
