# Packaging the 27 right-side actuator groups and their left-side counterparts

Use $L_{mt}$ for the complete pathway length, $L_m$ for the current length of each BPA, and $L_0$ for its resting length. At contraction fraction $\varepsilon$, $L_m = L_0(1-\varepsilon)$. Size the space for the BPA at each pose using $L_m$ and the inflated diameter. Check the fittings, tendon, guides, and pulleys separately. For vastus intermedius, hold [the original tibial insertion](../PathAudit/FRAME_CHECK.md) fixed.

**Start with the deepest constrained routes. Reserve each solution only after checking both sides in the same pose.** Retain alternative routes so that one deep muscle cannot occupy the only usable space for a more superficial muscle.

## Why the order matters

The [pilot](SUMMARY.md) demonstrated three problems that affect the choice of algorithm.

- The first nominally clear gastrocnemius bank blocked every shortlisted hamstring block. Reopening that bank made room for ten hamstring BPAs. Two separately placed BPAs brought the total to twelve. Only seven of eleven calf BPAs then fit.
- A 10° sweep missed the closest approach of H5 to G1 near −115°. Jointly translating the axes by at most 6.88 mm increased their gap from 0.82 to 3.20 mm at 38 mm diameter. [Before and after](H5_G1_gap.csv)
- The right hip sits just 65 mm from the body midline. The provisional right layout clears the tested right-side surfaces but a mirrored assembly has 15 overlapping pairs at neutral. A layout that needs both thighs cannot be approved one side at a time.

![Two neutral sections and clearance through flexion](packaging.png)

The [earlier whole-leg trial](../../../../Functional_Routing_20261027/campaign_20261103/run_20261106_whole_leg_pack/WHOLE_LEG_PACKAGING_REPORT.md) retained the older routes and actuator counts. In its compliant branch, only two of 27 groups cleared all the modeled tests. BPA conflicts fell from 46 to 31 and hardware conflicts from 85 to 76, while active force coverage fell from 88.5% to 86.5%. Use that trial as an example of the tradeoff. The current CAD and route candidates need their own baseline.

## 1. Establish the assembly and protected space

1. Freeze one CAD revision and store hashes for the assembly, its meshes, and the 27-site inventory. Identify the right and left hip frames, pelvis datum, actual knee linkage, ankle axis, and heel point. Keep the robot convention x anterior, y superior, and z right. Use the link transforms in [register.py](register.py) and compare against [the home and through-motion stations](station_sweep.csv).
2. Carry attachment coordinates in their owning frames. For an existing world landmark, transform its location from the original body to the common frame at neutral, then apply the inverse robot body transform. For an attachment meant to follow a pivot, preserve its offset to the matching robot landmark instead. Decide which rule applies to each attachment before optimization. Constrain the result to an actual mounting surface. Keep the human model for torque and direction targets.
3. Solve the knee linkage at each sampled angle. Use a projected cam plane only for contact calculations. Reserve its actual width and side supports in three dimensions. The 86.97 mm frame-origin separation is not a translation for every point.
4. Reserve structure, joint motion, stop faces, valves, supply tubes, fastener access, and the opposite limb first. Include wrench access and the assembly sequence. Use measured dimensions for fittings, blocks, guides, and elbows where available. An unknown hardware dimension leaves that route provisional.
5. Use a symmetric pair at neutral for fast rejection. With identical mirrored BPAs and a 3 mm gap, each outer surface must stay at least 1.5 mm on its own side of the symmetry plane for a simple straight-sided division. Then check the actual two sides at simultaneous angles. Include both handoffs, deep knee flexion with hip flexion, crossed legs, and foot clearance. An asymmetric installation can be checked directly without that preliminary half-space restriction.

## 2. Build a dependency order

Keep the original IDs in [route_configurations.csv](../../route_configurations.csv). The table assigns every site to a search neighborhood. Within each neighborhood measure how much space remains before deciding its exact order. A two-joint route participates in both neighborhoods it crosses.

| First search neighborhood | Sites in the inventory | Space to protect |
|---|---|---|
| Lumbar and trunk | 1 ercspn, 2 intobl, 3 extobl | Spine, pelvis, trunk brackets, and trunk motion |
| Hip and deep pelvis | 26 iliacus, 27 psoas, 25 add_mag, 24 glut_max | Hip assembly, inner thigh, and adjacent lumbar mounts |
| Knee and thigh | 11 vas_int, 10 bifemsh, 5 semimem, 4 bifemlh, 8 rect_fem, 9 grac, 6 sar, 7 tfl | Cam, linkage, patellar corridor, and posterior clearance with the shank |
| Ankle and foot tendons | 15 tib_post, 21 flex_hal, 20 flex_dig, 16 tib_ant, 23 ext_hal, 22 ext_dig, 17 per_brev, 18 per_long, 19 per_tert | Narrow guide channels, wrap radii, toe motion, and heel frame |
| Posterior shank | 12 soleus, 13 med_gas, 14 lat_gas | Deep BPA bay, ankle exit, and knee–thigh overlap |

The neighborhoods describe conflicts, not a fixed anatomical layering. Reserve cable channels at the knee and ankle before filling large proximal bays. For each group, generate a small set of feasible mounting pairs and measure its nearest surface gap, fraction of the span near structure, and number of remaining mounting choices. Reject a centerline through a solid before sorting. Process the deepest feasible group first. Break ties in favor of the fewest valid mount pairs and the most shared joint crossings. Recalculate availability after each reservation.

## 3. Create exclusion boxes that move with the model

The [pilot coordinates](repaired_mounts.csv) describe the endpoints of straight BPAs in the thigh or shank frame. The [3,146 boxes](repaired_boxes.csv) refer to those 26 BPAs in the **right thigh frame**, in millimeters, over 121 simultaneous knee poses. They are examples for implementing the next solver. They exclude end hardware. None are accepted reservations.

For a BPA with endpoints **a** and **b**, radius R, and allowance c at pose q, expand the span between the endpoints by R + c on each side of every coordinate.

```text
lower(q) = min(a(q), b(q)) − (R(q) + c) · [1, 1, 1]
upper(q) = max(a(q), b(q)) + (R(q) + c) · [1, 1, 1]
```

The pilot uses 19 mm radius and 3 mm padding on each stored box. Compare an unpadded candidate envelope to the padded reservation for fast rejection of distant pairs. Overlapping boxes only trigger detailed distance checks. Charge the physical pair allowance once. Narrow tests use finite segment distance minus both radii, capsule-to-triangle distance, signed solid containment, and exact hardware shapes where available. Use oriented boxes or a chain of shorter boxes for long diagonal spans and for curved cable guides.

Use a separate box list for each simultaneous full-body pose. A single union of all poses can reject two routes that never enter the same space at the same time. A union may accelerate screening, but it cannot determine the final clearance. Index a reservation by group, side, component, link frame, pose ID, and model revision.

| Component | Proposed treatment |
|---|---|
| BPA against bone or CAD | Start from the existing 1 mm allowance. Add quantified registration, placement, and load uncertainty before acceptance. Reject containment as well as surface crossings. |
| Fixed and moving hardware | Require 3 mm to retained hardware in the pilot policy, plus a measured service margin. Model tackle stroke, pin travel, full fittings, stops, and cable end sweeps. |
| BPAs in the same bank | Reject interpenetration. Use a 3 mm clearance target in this strict branch, with diameter varying from 20 to 38 mm over 0–24% contraction. |
| BPAs in different layers | Keep the existing soft-interference branch for comparison. Use the strict 3 mm test for a clearance claim. Report penetration depth and affected angles in the soft branch. |
| Tendon and Bowden housing | Reserve the housing outside diameter, minimum permitted bend radius, anchors, free cable segments, and motion at terminations. A fixed-length housing contributes no varying free-span length. Recalculate the exposed lengths and mounting reactions. |
| Cam or pulley | Include measured flange and sheave widths, actual moving guide points, tangency, allowable contact, minimum bend radius, retention at the limits, and pull direction. Count the hardware only after the reeving diagram is defined. |

The 1 mm and 3 mm checks are modeling assumptions for screening. They are not manufacturing tolerances. The present 1.27 mm minimum surface bound leaves only 0.27 mm above the screening allowance, with no allowance yet for mounting error.

## 4. Seed, solve, reserve, and revisit

1. **Seed from the closest valid points.** Start in the native frame of each attachment. For a more superficial route, project candidate centerlines to the exterior of the previously retained envelopes. Move along a local outward normal by both radii and the allowance. Try adjacent mounting holes, both sides of a guide, and staggered fittings. Reject a seed if it requires a bracket with no supporting structure.
2. **Enumerate the discrete choices.** Use available 10 or 20 mm actuators, integer counts, separate or shared cables, one or more banks, ratios 1 through 3, and fixed guides, cam, or Bowden routing as applicable. Use four 20 mm units per former 40 mm unit as an initial count only. Test fewer and more individually. For a shared block, sum actuator reactions on that block before computing compliance.
3. **Solve the continuous variables.** Vary mounting coordinates within the permissible surface patches, guide locations, bank orientation, axial stagger, resting BPA length $L_0$, and tendon length. Recompute contact, length, signed moment arms, and the force balance every time a point moves. Handle changes in cam contact explicitly. Use the existing MATLAB route routines for the nonlinear check, with a bounded coarse search followed by local refinement.
4. **Check installation before maximizing torque.** Require the actual cable and BPA to reach the longest installation pose under a specified assembly tension. Independently check the shortest pose, vented fit, and end-stop stroke. For an adjustable tensioner, optimize only within documented adjustment travel and stiffness. The 58–65 mm lumbar length deficit fails this evidence requirement. The measured knee stiffness parameters describe effective system compliance. They do not establish a permitted lumbar bracket displacement.
5. **Rank feasible solutions.** First require finite, active lines, pressure and stroke limits, correct torque direction, and hard clearance at every required pose. Next compare the minimum signed torque surplus on each axis. Among full-coverage designs, maximize remaining mounting space and clearance, then reduce actuator count, hardware count, and sensitivity. Keep a separate record of failed constraints and near misses. A high torque surplus cannot erase a collision.
6. **Retain alternatives.** Keep three geometrically distinct candidates per accepted site as a starting budget. If a later site fails, identify the obstructing component and pose. Reopen the smallest affected group of two or three sites and solve them together. An infeasible site never receives a permanent box. If all alternatives fail, preserve the best partial assignment, the missing count, and the blocking pairs.
7. **Correct narrow gaps locally.** At the closest points on two segments, take the unit vector along their separation. Project small changes of both local mounting positions onto that vector in the current pose. Require the projected increase to cover the clearance deficit. Minimize the largest coordinate move plus 0.025 times the total absolute movement. Rebuild every box, recompute mechanical output, and verify distances on the changed geometry. The [pilot linear program](repair_clearance.py) bounded each coordinate change to ±12 mm and validated all 325 pairs. Its scope was geometric.
8. **Refine the pose set.** Add interval midpoints where gaps approach their limits, where a contact switches, or where the active guide changes. Use independent swept-volume bounds or finer sampling around minima. Include all hip, knee, ankle, and lumbar combinations required by the actual robot, then replay motion from the intended gait. Recompute force at the same pose as clearance. Repeat finalists in a new process.

## 5. What to implement next

Reuse [the compliant mechanics](../../../../Functional_Routing_20261027/campaign_20261103/mech/fr_mechBuild.m), [BPA model](../../../../Functional_Routing_20261027/campaign_20261103/fr_sleevePrimitives.m), [existing envelope builder](../../../../Functional_Routing_20261027/campaign_20261103/pack/fr_envelope.m), [obstacle tests](../../../../Functional_Routing_20261027/campaign_20261103/pack/fr_obstacles.m), and [finite segment distances](../../../../Functional_Routing_20261027/campaign_20261103/fr_wholeLegPack.py). Replace the survey alignment with the frozen CAD kinematics for the robot branch. Keep each accepted route, geometry hash, component dimensions, pressure, pose list, margins, and rejection witnesses together so the solver can resume.

**First milestone.** Re-solve the three leg groups bilaterally with the knee linkage, actual mounting holes, and both calf banks present from the start. Include the missing four calf lines per side or demonstrate that a revised guide geometry needs fewer. Recompute all cable lengths and torques from the actual separated placements. Compare against the same target grids used here. A successful milestone needs every line placed and active, both sides clear, and every signed torque target met. A failed milestone should return the closest pose and the responsible parts. Only then extend the reservation sequence to the other neighborhoods.

The full bilateral, all-group optimization remains proposed. The completed experiments are the four force re-solves and the three-group right-side BPA study with a symmetric neutral rejection test.
