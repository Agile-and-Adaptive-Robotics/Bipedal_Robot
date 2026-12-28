# Controller sources for Chapter 6 and Appendix F

The six exports below reproduce the signed chemical connections in the indicated configurations. The four human-model rows refer to the prescribed sensory input comparison in Appendix F, label `tab:app_controller_tests`. Its final fit is D. In that comparison, muscle signals come from the recorded trajectory. A muscle-to-sensor arrow describes the origin of a signal, and the simulated motor output cannot change that trajectory. For the two robot models, sensors respond to simulated motion and loading.

| Export | Configuration | Neurons | Positive maximum conductance | Motor command RMSE in D |
|---|---|---:|---:|---:|
| [w2lvar.csv](w2lvar.csv) | W2Lvar | 892 | 3,294 | 0.390 |
| [s3k.csv](s3k.csv) | s3k | 420 | 1,604 | 0.357 |
| [syn6.csv](syn6.csv) | syn6 | 798 | 3,796 | 0.232 |
| [biw2lvarplus.csv](biw2lvarplus.csv) | BiW2Lvar+ (archive name hunt) | 1,029 | 6,773 | 0.192 |
| [robot2372.csv](robot2372.csv) | robot2372, reduced lift | 264 | 704 | — |
| [aarl.csv](aarl.csv) | AARL biped model, Y7 | 262 | 650 | — |

The connection count includes conditional pathways with positive maximum conductance. The BiW2Lvar+ network also reserves 2,649 zero-valued entries at this reference configuration. The CSV gives the maximum conductance in µS and potentials in mV, with + for excitation and − for inhibition. The last column indicates modulation by descending drive, load, or pose. Values are the reference settings before that modulation. The recorded experiments used the same signed wiring at several levels of gain. A connection alone does not establish activation.

## Two views per controller

Use one ipsilateral circuit and identify contralateral paths explicitly. In the knee examples, VM denotes vastus medialis and BFSH the short head of biceps femoris. In the four human-model comparisons, VM group Ia, II, and Ib afferents excite the extensor rhythm generator (RG), and iliacus Ia and II excite the flexor RG. Heel events are disabled in the prescribed-input comparison. The group Ib contribution to the central circuit varies with loading. A separate motor panel can show the following representative paths.

- **W2Lvar.** Show the paired hip, knee, and ankle pattern formation (PF) circuits. VM Ia, II, and Ib excite knee extensor PF. BFSH Ia and II excite both knee flexor and hip extensor PF. Knee extensor PF excites VM, and both hip extensor and knee flexor PF excite BFSH. Ia excites its own motor neuron (MN) and inhibits the antagonist through an Ia interneuron. Group II acts through excitatory and inhibitory interneurons. Group Ib has a local inhibitory pathway and a shared excitatory knee extensor pathway. The VM MN excites its Renshaw cell, with no active return from that cell.
- **s3k.** The extensor PF channels E1 and E2 excite VM. E1 and F1 excite BFSH. Ia inhibits the antagonist MN directly. Ia and II excite the same muscle's MN directly. Ib inhibits it directly and also recruits the shared excitatory knee extensor interneuron. The 420-neuron D configuration is distinct from the 410-neuron comparison elsewhere in the manuscript.
- **syn6.** The extensor RG excites S2, S3, S5, and S6. The flexor RG excites S1, S4, and S5. For representative feedback, VM Ia and II excite S1, S2, and S4, and VM Ib excites S2. S1, S2, and S4 excite VM. S1, S3, S4, S5, and S6 excite BFSH. The local Ia, II, and Ib pathways include the interneurons described for W2Lvar.
- **BiW2Lvar+.** The rectus femoris PF neuron combines hip flexion with knee extension. The hamstring PF neuron combines hip extension with knee flexion. The corresponding Ia and II afferents excite both circuits through their respective PF neurons. These two PF neurons excite the rectus femoris and long head of biceps femoris MNs, respectively. Each MN excites its Renshaw cell, which inhibits its own Ia interneuron and other Renshaw cells. The return to the same MN has zero strength in D. The pelvic and torso CSVs are separate initial-pose configurations from the mechanical comparisons.
- **robot2372 and AARL biped model.** The representative VM and BFSH projections resemble s3k. Both robot controllers receive heel and toe excitation at the extensor RG and heel inhibition at the flexor RG. Only robot2372 includes the LBIN input to the extensor RG. Neither robot has an explicit afferent-to-PF synapse. In Y7 the external torque allocator cancels the net synaptic current at each MN and applies its corrective current. Distinguish the compiled neural circuit from this intervention.

## Reproduction and provenance

[extract.py](extract.py) constructs these networks without advancing neural or mechanical time. From this folder run the following in PowerShell.

```powershell
$py = 'D:/Anaconda/envs/myo/python.exe'
foreach ($case in 'w2lvar','hunt','syn6','s3k','robots') { & $py -B extract.py $case }
& $py -B verify.py
```

- [Four archived fits](file:///D:/Users/Ben%20Bolen/ControllerTraining_20261104/four_muscle_refit/) contain the construction code in each source_snapshot folder, the archived output method, training/B through D, and source hashes. The CSV uses the fit B commissural factors, C motor gains, and D feedback and motor factors. [Verification](verification.json) records all 84 matching source hashes, source counts, active central projections, and archived error measures. The individual source JSON files record the inputs of each export. The W2L file in this folder comes from a separate implementation and uses its own column names.
- [Robot controller projects](file:///D:/Users/Ben%20Bolen/Connectome_Editor_Projects/Robot_controllers/) and [validated matrix exports](file:///D:/temp/robot_connectomes_20261212/) identify the robot2372 and AARL_Y7 circuits. See [robot2372 sensing](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/robotbody_curriculum.py) and [AARL biped model allocation](file:///C:/Users/Ben%20Bolen/Dissertation_Handoff/Advisor_Scoring/Dec11_CAD_Stepping/y7/cad_physical_allocator.py).
- [Earlier BiW2Lvar+ projects](file:///C:/Users/Ben%20Bolen/Dissertation_Handoff/Advisor_Scoring/Dec10_BiW2Lvar_Visuals/connectome/whole_body/) cover the pelvic and torso comparisons. The standing-family editor projects and those mechanical fits differ from fit D.
