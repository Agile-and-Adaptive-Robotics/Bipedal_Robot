# W2L sensory pathways and the two ground tests

[Circuit index](file:///C:/Users/Ben%20Bolen/Dissertation_Handoff/Advisor_Scoring/Dec14_Review/Chapter6_Final/Research/PF_Ia/README.md) · [Bilateral connections and sampled currents](W2L_pathways.csv) · [Verification script](verify_w2l.py)

**Both models use the same two-step route for reciprocal inhibition.** The extensor pattern formation (PF) neuron excites the extensor Ia interneuron, which inhibits the flexor motor neuron (MN). The flexor pathway reverses those roles. The models differ in how strongly those synapses drive the receiving neurons and how muscle feedback reaches the rhythm generator (RG) and PF layers.

## Which model produced each result?

| | W2L108 on the virtual walker | Bilateral SNS on the Li walker |
|---|---|---|
| Neural model | AnimatLab parameters and equations implemented in [the native controller](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/virtual_walker_20261031/native_kernel.py#L13), with 108 neurons and 216 synapses | [SNS-Toolbox adaptation](file:///D:/temp/dec14_review/crossed/base.py#L16), with 100 neurons and 208 synapses |
| Mechanics | [MuJoCo treadmill, rails, and guides](file:///D:/Users/Ben%20Bolen/NeuroCampaign_20261031/LiDeng_W2L_20261104/fresh_repeat/W2L_VirtualWalker_Newer/repeat/model.xml) | [MuJoCo model of Li’s walker](file:///D:/temp/dec14_review/crossed/plane.xml) constrained to the sagittal plane |
| Simulation and scoring interval | 10 s, evaluated from 1 to 10 s | 30 s, evaluated from 2 to 30 s |
| What was counted, left / right | 8 / 7 unloaded swings meeting clearance and load criteria | 21 / 22 load onsets, giving 20 / 21 complete same-foot strides |
| Assistance | Mean upward force from the rails and guides was 29.52% of body weight. Harness force was zero. | The plane constrained lateral motion, roll, and yaw. The guide applied no fore–aft force, vertical lift, or pitch torque. |
| Displacement | 0.908 m relative to the moving belt over all 10 s. The trunk moved −0.043 m in world coordinates. | The trunk advanced 15.681 m over the 28 s scored, averaging 0.560 m/s. |
| Fresh process | [All saved numerical arrays identical](file:///D:/Users/Ben%20Bolen/NeuroCampaign_20261031/LiDeng_W2L_20261104/FRESH_VERIFICATION.json#L9) | [All 25 arrays identical](file:///D:/temp/dec14_review/crossed/repeat_checks.csv#L19) |

The [W2L108 test](file:///D:/Users/Ben%20Bolen/NeuroCampaign_20261031/LiDeng_W2L_20261104/FRESH_VERIFICATION.json#L44) required more than 1 mm of whole-foot clearance for at least 80 ms, a peak of at least 10 mm, and less than 2.5% of body weight on that foot. The opposite foot had to bear more than 5% of body weight for at least half the interval. All 14 transitions between qualifying swings alternated. The first and last left intervals touch the limits of the scoring window. These counts describe intervals satisfying the test and should not be reported as eight and seven full strides. The [trial report](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/virtual_walker_20261031/RESULT_20261104.md#L14) distinguishes the mean upward assistance after 1 s from the net vertical assistance of 35.07% of body weight over the entire trial.

The [sagittal trial](file:///D:/temp/dec14_review/crossed/ground_audit.csv#L12) used successive load onsets of the same foot to define a stride. The mean stride period was 1.313 s on each side. The [analysis](file:///D:/temp/dec14_review/crossed/RESULTS.md#L71) also reports foot slip, contact penetration, and ankle travel. A common test with the same body, constraints, time window, and event definition would be needed to rank these controllers. Both tests demonstrate repeatable assisted stepping. Neither establishes independent three-dimensional balance.

## What changed between versions?

1. **Bilateral sensory feedback.** The [original construction script](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/Walker_2_Layer_CPG_BilateralRG/tools/build_aff.pl#L41) added four flexor type II neurons and 24 links from hip and knee feedback into the RG and PF layers. Its initial value of 0.1 µS prevented alternation. The [development record](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/Walker_2_Layer_CPG_BilateralRG/tools/SESSION_NOTES_20260916.md#L22) gives the revised value of 0.01 µS. The [W2L108 source](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer.asim) contains all 24 connections at 0.01 µS.
2. **W2L108.** The [experiment record](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/virtual_walker_20261031/EXPERIMENT_RECORD.md#L78) identifies 12 additional type II neurons, one for each muscle. Each excites the MN of the same muscle through a 0.005 µS synapse. The four earlier type II pathways into RG and PF remain separate. The [ankle correction](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/virtual_walker_20261031/EXPERIMENT_RECORD.md#L56) swapped four PF-to-MN targets because the native cell called `Ank MN ext` drives the dorsiflexor and `Ank MN flx` drives the plantarflexor. The [saved configuration](file:///D:/Users/Ben%20Bolen/NeuroCampaign_20261031/LiDeng_W2L_20261104/fresh_repeat/W2L_VirtualWalker_Newer/repeat/RESULT.json#L55) records each swap. The [32-trial search](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/virtual_walker_20261031/RESULT_20261104.md#L22) adjusted four shared parameters governing PF-to-MN recruitment, extra hip recruitment, neural timing, and toe-to-ankle MN conductance.
3. **Li walker mechanics.** The [conversion](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/w2l_li/make_w2l_li_model.py#L1) rebuilt the body and 12 muscle routes from Li’s project, preserving local joint and attachment coordinates and correcting the interpretation of rotations, box dimensions, and joint limits. The [muscle verification](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/w2l_li/verify_w2l_li_model.py#L7) tests whether tension pulls in the intended direction.
4. **Bilateral SNS on that body.** The [96-neuron template](file:///D:/temp/dec14_review/crossed/base.py#L16) gained one hip extensor type II neuron and one heel/Ib interneuron on each side. The [100-neuron design](file:///D:/temp/dec14_review/crossed/variant.py#L11) changed the sensory and contact connections. In the first version each extensor commissural interneuron inhibited the opposite extensor half-center. The [two revised connections](file:///D:/temp/dec14_review/crossed/WIRING.md#L7) excite the opposite extensor interneuron, which inhibits the local flexor half-center. This restores a pathway already present in the 96-neuron template. Neither revision changed the 12 PF-to-Ia synapses. The crossed change alone failed the ground test. [Retiming and conductance fitting](file:///D:/temp/dec14_review/crossed/RESULTS.md#L36) changed the common RG inactivation time constant to 210 ms and then fitted 21 shared conductances affecting 62 synapses.

### When did the excitatory pathways first appear?

The [September construction script](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/Walker_2_Layer_CPG_BilateralRG/tools/build_aff.pl#L2) added these pathways before the 108-neuron model. The [5.1 s suspended trials](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/Walker_2_Layer_CPG_BilateralRG/tools/SESSION_NOTES_20260916.md#L111) recorded a rhythm period of 0.451 s with the commissural connections and 0.477 s after adding the 24 excitatory projections at 0.01 µS each. The [parameter notes](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/Walker_2_Layer_CPG_BilateralRG/tools/SESSION_NOTES_20260916.md#L22) report about 0.8 s at 0.05 µS and loss of alternation at 0.1 µS. Those trials measured sensitivity to adding and strengthening excitatory inputs. A direct test against the inhibitory arrangement would require the same mechanics, drive, and evaluation conditions for both.

## How the two synapses work

For a chemical synapse, let `Vpre` and `Vpost` be the presynaptic and postsynaptic voltages in mV. The presynaptic voltage determines the fraction `a` of maximum conductance. The reversal potential `E` sets the voltage at which the current changes sign. With `gmax` in µS, the current `I` is in nA. Positive current depolarizes the receiving cell.

```text
a = min(1, max(0, (Vpre − Von) / (Vsat − Von)))
I = gmax × a × (E − Vpost)
```

The [native equations](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/virtual_walker_20261031/native_kernel.py#L13) and [SNS implementation](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/build_network.py#L75) use this driving force. W2L108 assigns −60 mV at rest to PF neurons and Ia interneurons, and −100 mV to MNs. To express a synapse relative to rest, subtract the **presynaptic** resting potential from both activation limits and the **postsynaptic** resting potential from the reversal potential.

| Knee connection and voltage convention | Maximum conductance (µS) | Onset to saturation (mV) | Reversal (mV) |
|---|---:|---:|---:|
| PF → Ia interneuron, native | 0.5 | −60 to −55 | −40 |
| Same synapse expressed relative to rest | 0.5 | 0 to +5 | +20 |
| PF → Ia interneuron, SNS | 0.5 | 0 to +5 | +8 |
| Ia interneuron → antagonist MN, native | 2 | −60 to −40 | −100 |
| Same synapse expressed relative to rest | 2 | 0 to +20 | 0 |
| Ia interneuron → antagonist MN, fitted SNS | 0.1673 | 0 to +5 | −5 |

At full PF activation with the receiving interneuron at rest, the native current is 0.5 × 20 = 10 nA. The SNS current is 0.5 × 8 = 4 nA. The SNS inherits its [reversal potential](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/build_network.py#L152) from the existing spinal controller. Its [W2L implementation](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/w2l_cpg/build_w2l_net.py#L94) uses that value throughout the excitatory connections. A change of reference alone would preserve the current. At the second synapse, native reversal equals MN rest, so opening it at rest increases conductance without a net current. As the MN depolarizes the synapse draws current away from it. This is shunting inhibition. In the SNS the inhibitory reversal lies 5 mV below rest.

[Deng et al. (2022), Table A2](file:///C:/Users/Ben%20Bolen/Downloads/biomimetics-07-00226-with-cover.pdf#page=17) gives the two native rows for the 1 Hz design. The [bilateral AnimatLab project](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/Walker_2_Layer_CPG_BilateralRG/Walker_2_Layer_CPG_BilateralRG.aproj#L6541) and [W2L108 file](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer.asim#L250) agree on the PF input. The separate [Deng biarticular rat project](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/Deng_Biarticular_Rat/Source/Original_Biarticular_net.aproj#L7897) sets the PF-to-Ia synapse to 0.5 µS, −65 to −20 mV activation, and −10 mV reversal. [Rat134 connections 66 and 72](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/functional_subnetwork_review/rat134/edges.csv#L66) identify the corresponding knee pathways. A parameter from the published 1 Hz case cannot be assigned to every rat project.

## Which signals reach the RG and PF layers?

The source files use `Ia IN` for the afferent receiving the sensory current and `Ia` for the interneuron inhibiting the antagonist MN. This interneuron also has excitatory outputs in W2L108. Signs belong to individual synapses. The table applies separately to the left and right sides.

| Origin | Native W2L108 | Bilateral SNS on the Li walker |
|---|---|---|
| Hip or knee flexor Ia | Afferent excites the Ia interneuron. Its output excites the flexor RG and same-joint flexor PF half-centers. | Hip flexor afferent inhibits the extensor interneurons of RG, hip PF, and knee PF. Knee Ia remains in the local reflex circuit. |
| Hip or knee flexor II | Excites the flexor RG and same-joint flexor PF half-centers. | Hip flexor II inhibits the same three extensor interneurons as hip flexor Ia. |
| Hip extensor II | Separate type II relay excites the hip extensor MN. | Inhibits the flexor interneurons of RG, hip PF, and knee PF. |
| Extensor Ib | Hip and knee Ib excite their respective extensor PF half-centers and the extensor RG. | Ankle Ib excites the extensor interneurons of RG, hip PF, and knee PF. It also excites the heel/Ib interneuron. |
| Heel contact | Excites same-side extensor RG, hip PF, knee PF, and MNs labelled extensor, plus the opposite flexor RG. | Excites the heel/Ib interneuron, which excites same-side extensor RG, hip and knee PF, and extensor MNs. It inhibits the opposite flexor RG. |
| Toe contact | Excites the same-side `Ank MN ext`, which drives dorsiflexion in this version. | Excites the same-side [plantarflexor MN](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/connectome_templates.json#L304748) only. |

Each extensor interneuron inhibits the corresponding flexor half-center. Inhibiting that interneuron can therefore release the flexor half-center from inhibition. The [sensory inputs](file:///D:/temp/dec14_review/wiring/sensor_variant.py#L1) and [connections](file:///D:/temp/dec14_review/crossed/variant.py#L40) describe the implemented SNS. Of its 24 direct muscle feedback connections to RG and PF interneurons, 18 carried negative and six carried positive current. The native model’s 24 connections to the half-centers all carried positive current at some point.

## Currents reconstructed from the saved voltages

Each row follows PF excitation of one Ia interneuron and its inhibition of the opposite knee MN. The first value is the largest positive current and the second the most negative current, in nA. The two extrema can occur at different times.

| Knee PF phase → inhibited MN | W2L108 left | W2L108 right | SNS left | SNS right |
|---|---:|---:|---:|---:|
| Extensor → flexor | +8.513 / −1.760 | +8.514 / −1.856 | +3.178 / −0.265 | +3.177 / −0.266 |
| Flexor → extensor | +8.475 / −2.498 | +8.475 / −2.179 | +3.073 / −0.299 | +3.073 / −0.298 |

All 12 PF inputs and all 12 Ia inhibitory outputs carried current in the expected direction in each recording. The Ia interneuron also receives sensory and recurrent inputs. Establishing how much the PF input alone changes the movement would require a trial with that connection selectively disabled.

The [verification script](verify_w2l.py) reads the [W2L108 recording](file:///D:/Users/Ben%20Bolen/NeuroCampaign_20261031/LiDeng_W2L_20261104/fresh_repeat/W2L_VirtualWalker_Newer/repeat/trajectory.npz) and [SNS recording](file:///D:/temp/dec14_review/crossed/runs/long_plane_thresh_3_08.npz). It matches the native files by SHA-256, keeps two identically labelled knee Renshaw cells separate by ID, and compares both sides of each selected pathway. The [CSV](W2L_pathways.csv) identifies native connections by XML ID and SNS connections by [file row](file:///D:/temp/dec14_review/crossed/final/synapses.csv). Both voltage records are sampled every 2 ms. The native model took ten 0.2 ms neural steps between samples, so peaks between observations may be larger. These are calculated currents at saved voltages.

## Proposed appendix comparison

> I tested two bilateral controllers under different mechanical constraints. In the treadmill model, eight left and seven right swings met the load and clearance criteria during the final nine seconds. The upward force from the rails and guides averaged 29.5% of body weight during that interval. In a separate test, the Li walker moved in the sagittal plane without vertical lift, fore–aft assistance, or pitch correction. The trunk advanced 15.68 m in 28 s, and the mean stride period was 1.31 s on each side. In both tests, reconstructed synaptic currents showed that pattern formation neurons excited Ia interneurons and that these interneurons inhibited antagonist motor neurons.

