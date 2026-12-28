# Appendix E evidence for the dissertation revision

[The revised appendix](../Editorial_Revision/src/chapters/96-AppendixE.tex) incorporates the corrections below. The [new motion and torque tests](Benchmarks.md) are complete. The notes below document the earlier source.

Line numbers refer to the [December 15 source](../src/chapters/96-AppendixE.tex) before the pending revision. This note uses the archived outputs and scripts. No simulations were repeated.

## E.1 and E.1.2 — What the conversion changed

**Name the reference for each quantity.** Compare joint directions and moment arms in the converted Gait2392 model with the original OpenSim model at the same joint positions. Compare the active forces in Table E3 with the OpenSim static optimization of the scaled subject01 walk. The generic model and the scaled subject serve different purposes.

**Separate the converter's optimization from the dissertation comparison.** MyoConverter’s [geometry conversion](https://myoconverter.readthedocs.io/en/latest/step1.html) describes auxiliary bodies and constrained motion for moving and conditional path points. Its [muscle kinetics optimization](https://myoconverter.readthedocs.io/en/latest/step3.html) fits the two endpoints of each operating range plus active and passive force scales. This is a conversion step. Table E3 compares two calculations after conversion, without fitting either to subject01’s force history.

OpenSim's [Gait 2392 and 2354 Models](https://opensimconfluence.atlassian.net/wiki/spaces/OpenSim/pages/53086215), updated March 26, 2024, documents two limitations under *Muscle geometry*. Above 60° of hip flexion, the GMAX3 path intersects the ischial tuberosity. Above 80°, GMAX1 and GMAX2 intersect deeper muscles. Either can distort the predicted moment arm. The [OpenSim tutorial](https://opensimconfluence.atlassian.net/wiki/spaces/OpenSim/pages/53088700) also discusses path intersections at extreme postures.

**Keep the exclusions separate.** The documentation does not attribute either problem to quadratus femoris, gemellus, or the muscle labeled `peri`. The [model file](file:///D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/mjc/gait2392_simbody/gait2392_simbody.osim) gives optimal fiber lengths of 54, 24, and 26 mm, respectively, on each side. The [project code](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/runner.py#L365) zeros both force scales for these six entries. Their paths remain in the file. Call this a modeling choice in the converted model. The OpenSim description does not recommend these exclusions.

**Table E1 needs one prose correction.** The [converted file](file:///D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/mjc/gait2392_simbody/gait2392_simbody_cvt3.xml#L1284) gives the right extensor hallucis longus a passive scale of 159.64 N. Its OpenSim maximum isometric force is 162 N. The other seven entries have the expected numeric scales. The [project modification](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/runner.py#L398) replaces only the eight active scales. Retain the active values in the table. Replace “Their passive scales already agreed” with “I left the passive force scales unchanged.”

The December 15 bibliography already has the Thelen and static optimization entries. This additional entry identifies the OpenSim model description.

```bibtex
@misc{opensim_gait2392_models_2024,
  author = {{OpenSim Project}},
  title = {{Gait} 2392 and 2354 Models},
  year = {2024},
  howpublished = {OpenSim Documentation, \url{https://opensimconfluence.atlassian.net/wiki/spaces/OpenSim/pages/53086215}},
  note = {Updated March 26, 2024}
}
```

## E.1.3 — Interpreting the knee figure

The [OpenSim description](https://opensimconfluence.atlassian.net/wiki/spaces/OpenSim/pages/53086215) explains the moving quadriceps insertion in the tibia frame and additional via points at deep knee flexion. The rerouting through the vastus medialis guide is a project modification to the MuJoCo conversion. In Table E2, rectus femoris at 0° has moment arms of 49.7 mm in OpenSim, −32.1 mm after conversion, and 65.7 mm after rerouting. The rerouting restored the direction of knee torque. Its magnitude at zero remained 32% above the reference. Retain this distinction in the figure and paragraph.

## E.1.5 — Who implemented the damping test?

The project’s [XML substitution](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/runner.py#L619) replaced only explicit damping attributes. A joint that inherited a value had no such attribute to replace. [The optional project routine](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/fsa_design_20261101/damping_repair.py#L25) reads the compiled damping and writes an explicit attribute before applying the restraints. There is no evidence of a MyoConverter defect here. Omit the debugging history and describe the final settings only in trials that used them.

The [independent script](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/physics_fidelity/benchmark.py#L94) belongs to this project. It compared MuJoCo displacement with the exact solution of a mass on a linear spring and viscous damper. The mass was 1 kg, stiffness 100 N/m, initial displacement 20 mm, and initial speed zero. It used a 2 ms step over 2 s. The [archived maximum absolute errors](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/physics_fidelity/runs/audit_20261030/RESULTS.json#L45) were 0.206, 0.149, and 0.0644 mm at 0, 2, and 10 N·s/m. The 0.065 mm bound applies only to the 10 N·s/m case. This isolated test measures integration accuracy for the specified damping. It cannot establish that all 19 body coordinates received their intended settings.

## Table E3 — Which improvements were included?

**The table already includes the corrected comparison.** All 48 printed coefficients of determination and root-mean-square errors agree at their printed precision with the [12 archived rows](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/muscle_force_compare.csv). No additional optimization fitted the predictions to the 126 recorded force values per muscle.

1. The [OpenSim analysis](file:///D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/zz_bsolve_analyze.xml) used the scaled subject01 model, inverse kinematics, and measured ground reactions to solve for activations. Its [force record](file:///D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/ResultsBSolve/zz_bsolve_StaticOptimization_force.sto) spans 0.492 to 2.492 s.
2. The [comparison script](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/_muscle_force_compare.py#L127) applies the project’s model modifications, coordinate signs, dependent coordinates, and joint speeds. It subtracts passive force from total force for the native MuJoCo column. Both columns use the same converted pathways and recorded activations. The older comparisons are optional diagnostics on lines 266–294.
3. The [Python force calculation](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/physics_fidelity/static_optimization_force.py#L24) reads Thelen parameters from the generic model used for conversion. It computes active capacity with an inextensible tendon at unit activation and multiplies that capacity by the recorded activation, following [OpenSim StaticOptimizationTarget](https://github.com/opensim-org/opensim-core/blob/4.4/OpenSim/Analyses/StaticOptimizationTarget.cpp#L97). A precise heading for the last pair of columns is “Thelen active force in Python.” The reference for both pairs is the OpenSim static optimization.
4. For rectus femoris, the coefficient of determination increased from 0.717 to 0.9953 and the RMSE decreased from 27.8 to 3.57 N. This result isolates the force calculation on a prescribed motion. It does not test tendon compliance, forward gait, or a new neural controller.

## E.1.8.1 — Which muscle model?

**Thelen2003.** The Gait2392, [subject01](file:///D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/subject01_simbody.osim), and [rerouted robot](file:///D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_robotbody.osim) files each have 92 Thelen2003 muscles and zero Millard2012 equilibrium muscles. The [single-muscle test](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/physics_fidelity/validate_thelen_dynamic.py#L11) explicitly instantiates OpenSim’s Thelen2003Muscle and compares it with the [Python implementation](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/physics_fidelity/thelen_dynamic.py). For implementation details see [OpenSim Thelen2003Muscle](https://github.com/opensim-org/opensim-core/blob/4.4/OpenSim/Actuators/Thelen2003Muscle.cpp#L305). Use `\citep{thelen_adjustment_2003,opensim_muscle_curves_44}` here. Retain Millard where [Appendix A](../src/chapters/92-AppendixA.tex) compares formulations explicitly.

The single-muscle test prescribed a change in total musculotendon length. An amplitude equal to 33% of the 100 mm optimal fiber length is 33 mm, or 66 mm peak to peak. This prescription does not guarantee a 33 mm change in fiber length because tendon stretch and pennation affect the length partition. Both the OpenSim sine input at line 49 and the Python length input at line 59 must use the same amplitude. Save the new test separately from the archived 2 mm test. Plot the achieved fiber and tendon lengths and count slack or bound events before interpreting force agreement.

