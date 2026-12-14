"""When each joint of the human reference moves, speeds up and slows down, as windows of the stride.

    D:\\Anaconda\\envs\\myo\\python.exe human_windows.py <reference npz> [sample width]

Phase 0 = loading onset of the right foot. Knee angle is negative when flexed; hip and ankle angles are positive in
flexion and dorsiflexion. Prints, for the right hip, knee and ankle, the windows in which the joint moves each way
(speed sign) and in which it speeds up each way (acceleration sign), after a moving average of the given width.
"""
import sys
import numpy as np

ref = np.load(sys.argv[1], allow_pickle=False)
W = int(sys.argv[2]) if len(sys.argv) > 2 else 7


def windows(sig, n):
    on = np.flatnonzero((sig > 0) & ~(np.roll(sig, 1) > 0))
    out = []
    for i in on:
        after = np.flatnonzero(sig[i:] <= 0)
        end = i + after[0] if len(after) else n
        out.append(f"{100 * i / n:.0f}-{100 * end / n:.0f}")
    return " ".join(out) or "none"


for j, names in (("hip", ("flexion", "extension")), ("knee", ("extension", "flexion")), ("ankle", ("dorsifl.", "plantarfl."))):
    y = np.asarray(ref["r_" + j], float).reshape(-1)
    n = len(y)
    z = np.convolve(np.r_[y[-W:], y, y[:W]], np.ones(W) / W, "same")[W:W + n]
    v = np.gradient(z) * n / 100.
    a = np.gradient(v) * n / 100.
    print(f"{j}: {n} samples; start {y[0]:.1f}; most {names[1]} {z.min():.1f} at {100 * z.argmin() / n:.0f} %; "
          f"most {names[0]} {z.max():.1f} at {100 * z.argmax() / n:.0f} %; end {y[-1]:.1f}")
    print(f"  moving toward {names[0]}: {windows(v, n)}")
    print(f"  moving toward {names[1]}: {windows(-v, n)}")
    print(f"  speeding up toward {names[0]}: {windows(a, n)}")
    print(f"  speeding up toward {names[1]}: {windows(-a, n)}")
