"""Animated GIF of a recorded trial: side view and front view of the whole model.

    D:\\Anaconda\\envs\\myo\\python.exe make_gif.py <trial name> <output gif> [first second] [last second] [frames per second] [max width px]

Uses the trial's saved model and its recorded pose every 2 ms. The side camera follows the pelvis. Text under the
pictures gives the time, the pelvis tilt, the trunk joint angle, and the right leg's hip and knee angles.
"""
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
name, out = sys.argv[1], sys.argv[2]
t0 = float(sys.argv[3]) if len(sys.argv) > 3 else 3.0
t1 = float(sys.argv[4]) if len(sys.argv) > 4 else 11.0
fps = int(sys.argv[5]) if len(sys.argv) > 5 else 15
width = int(sys.argv[6]) if len(sys.argv) > 6 else 520
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
a = np.load(str(HERE / name / "config.aligned.npz"), allow_pickle=False)
m = mujoco.MjModel.from_binary_path(str(HERE / name / "model.mjb"))
d = mujoco.MjData(m)
t, q = a["t"], a["qpos"]
adr = {n: int(m.joint(n).qposadr[0]) for n in ("pelvis_tilt", "lumbar_extension", "hip_flexion_r", "knee_angle_r", "hip_flexion_l", "knee_angle_l", "pelvis_tx")}
pelvis = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_BODY, "pelvis")
height = int(round(width * 0.78))
renderer = mujoco.Renderer(m, height=height, width=width)
step = max(1, int(round(1000 / fps / (t[1] - t[0]) * 1e-3 / (t[1] - t[0]) if False else 1. / (fps * (t[1] - t[0])))))
frames = []
for k in range(int(np.argmax(t >= t0)), int(np.argmax(t >= t1)), step):
    d.qpos[:] = q[k]
    mujoco.mj_forward(m, d)
    x = float(d.xpos[pelvis][0])
    views = []
    for azimuth, elevation, distance in ((90., -4., 2.9), (180., -4., 3.3)):
        cam = mujoco.MjvCamera()
        mujoco.mjv_defaultCamera(cam)
        cam.lookat[:] = [x, 0., 0.88]
        cam.distance, cam.azimuth, cam.elevation = distance, azimuth, elevation
        renderer.update_scene(d, camera=cam)
        views.append(renderer.render().copy())
    tilt, lum = np.degrees(q[k, adr["pelvis_tilt"]]), np.degrees(q[k, adr["lumbar_extension"]])
    hip, knee = np.degrees(q[k, adr["hip_flexion_r"]]), -np.degrees(q[k, adr["knee_angle_r"]])
    frames.append((np.concatenate(views, axis=1), f"t {t[k]:5.2f} s | pelvis tilt {tilt:5.1f} deg | trunk joint {lum:5.1f} deg | right hip {hip:5.1f} deg, knee bent {knee:4.1f} deg | forward {1000 * (x - q[0, adr['pelvis_tx']]):5.0f} mm"))
renderer._gl_context.free()
from PIL import Image, ImageDraw  # noqa: E402

pad = 26
ims = []
for rgb, text in frames:
    im = Image.fromarray(rgb)
    canvas = Image.new("RGB", (im.width, im.height + pad), "white")
    canvas.paste(im, (0, 0))
    ImageDraw.Draw(canvas).text((6, im.height + 6), text, fill="black")
    ims.append(canvas.quantize(colors=128).convert("P", palette=Image.Palette.ADAPTIVE))
pal = ims[len(ims) // 2]
ims = [im.convert("RGB").quantize(palette=pal) for im in ims]
ims[0].save(out, save_all=True, append_images=ims[1:], duration=int(round(1000 / fps)), loop=0, optimize=False)
print(f"{out}: {len(ims)} frames, {ims[0].width} by {ims[0].height} px, {Path(out).stat().st_size / 1e6:.1f} MB, {t0} to {t1} s")
print(frames[0][1])
print(frames[-1][1])
