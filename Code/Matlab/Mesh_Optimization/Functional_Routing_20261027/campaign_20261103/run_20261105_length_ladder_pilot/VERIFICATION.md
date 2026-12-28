# Length and travel ladder pilot

Easteregg2, MATLAB R2025a. The pilot used the November 5 repaired checkpoints as geometry and length seeds. It preserved the previous campaign. Each group and branch has its own MAT checkpoint.

## Tibialis posterior

The length refit cleared slack and stroke in both branches at direct 1× travel. No tackle sheaves were needed. The original stop still failed the conservative lead clearance by 3.17 mm. Moving the stop by 30.37 mm on the tibial patch cleared the tested local constraints with the foot points fixed. The recheck used 31 sampled poses per pass. The nominal tibial lead margin on the primary pass was 14.98 mm. The minimum margin above the conservative 2 mm requirement across the dense passes was approximately 7.1 mm.

The follow-up sizing screen compared nominal 10 mm and 20 mm BPAs, with up to three parallel actuators. The best locally feasible candidate in each branch used one nominal 20 mm BPA, direct 1× travel, and zero tackle sheaves. The rigid and compliant candidates met 19/31 and 2/31 sampled signed targets, respectively. Human targets on this grid were interpolated from the existing target samples. The rigid two-20-mm candidate met all coarse torque samples but failed bone clearance by 1.53 mm. The three-20-mm candidate also met the coarse targets but missed bone clearance by 6.53 mm.

The OpenSim previews show the blue display-only path against gray gait2392_robotbody reference routes. Both files were reopened and all four attachment frames and coordinates were verified. The MATLAB route plot additionally shows the sleeve axis and the provisional shank stop. The previews represent isolated candidates and do not establish assembled clearance.

## Edge cases

| Case | Branch | First gain with a length fit | Signed targets met, dense | Dense local constraint failures |
|---|---|---:|---:|---|
| Gracilis | Compliant | 1× | 22/31 | Bone clearance |
| Gracilis | Rigid | None through 3× | — | No sampled length fit |
| Combined vasti | Both | None through 3× | — | No sampled length fit |
| Psoas | Compliant | 1× | 9/31 | Bone clearance |
| Psoas | Rigid | 3× provisional | 1/31 | Bone clearance |
| Iliacus | Compliant | 3× provisional | 2/31 | Bone clearance |
| Iliacus | Rigid | 3× provisional | 0/31 | Bone clearance |
| Peroneus brevis | Compliant | 3× provisional | 0/31 | Bone and tibial lead clearance |
| Peroneus brevis | Rigid | 2× provisional | 7/31 | Bone and tibial lead clearance |

## Search scope

For each tested BPA rest length, the solver brackets the tendon length that first removes slack using bisection to 0.25 mm. It checks the contraction ceiling and tendon span, then runs the full objective only on viable length pairs. It tries a higher gain only when a sampled taut pair still hits the stroke limit and the current gain has no sampled viable pair. Rest lengths are sampled, so failure in this pilot does not prove that the continuous length space is infeasible.

The 2× trial uses a fixed dead end and one moving sheave. The 3× trial uses a moving dead end, one fixed return sheave, and one moving sheave. The ideal parallel-fall travel and force ratios passed the work-balance check. Higher-gain candidates still need actual sheave centers, tangent paths, reaction loads, and clearance qualification. No 2× or 3× layout was accepted as a physical design in this pilot. The full 27-group campaign and Blender export were not started.
