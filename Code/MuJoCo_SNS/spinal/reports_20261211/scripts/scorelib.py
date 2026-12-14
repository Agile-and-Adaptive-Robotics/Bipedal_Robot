"""Score of a measured trial against the human landing benchmark. Smaller is better.

Deficits: knee at landing at most 15 deg flexed (knee angle is negative when flexed, so the deficit is -15 minus the
angle), hip at landing at least 27 deg flexed, toe at landing at least 440 mm ahead of the pelvis (divided by 20),
hip range at least 58 deg and knee range at least 65 deg (each divided by 2), 60 for each cleared swing a foot has
fewer than three of, 4 per degree of trunk lean beyond 35 deg, minus 20 when the evaluator accepts the trial.
"""
import numpy as np


def mean(o, prefix):
    v = [o[k] for k in o if k.startswith(prefix) and o.get(k) is not None]
    return float(np.mean(v)) if v else None


def parts(o):
    knee, hip, reach = mean(o, "kneeland_"), mean(o, "hipland_"), mean(o, "reach_")
    hr = (o.get("hip_flexion_r_max") or 0) - (o.get("hip_flexion_r_min") or 0)
    kr = (o.get("knee_angle_r_max") or 0) - (o.get("knee_angle_r_min") or 0)
    if knee is None or hip is None or reach is None:
        return None
    try:
        swings = [int(x) for x in str(o.get("swings")).split("/")]
        few = max(0, 3 - min(swings)) if len(swings) == 2 else 3
    except ValueError:
        few = 3
    return dict(knee=max(0., -15. - knee), hip=max(0., 27. - hip), reach=max(0., 440. - reach) / 20.,
                hip_range=max(0., 58. - hr) / 2., knee_range=max(0., 65. - kr) / 2., swings=60. * few,
                lean=4. * max(0., abs(o.get("lean_deg") or 0) - 35.), accepted=-20. if o.get("accepted") else 0.)


def score(o):
    p = parts(o)
    return 500. if p is None else sum(p.values())
