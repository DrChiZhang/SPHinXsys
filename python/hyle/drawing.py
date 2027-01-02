"""Images of a robot and the particles of a liquid or a granular material, drawn by MuJoCo. Used by :mod:`hyle.robot`, and as a separate process by
:mod:`hyle.recording`: ``python drawing.py <folder with states.npz>``, which does not need the other parts of the package."""
import json
import os
import subprocess
import sys

import mujoco
import numpy as np

WATER, SAND, SOFT = (0.16, 0.47, 0.84, 1.0), (0.80, 0.64, 0.40, 1.0), (0.90, 0.52, 0.50, 1.0)


def create_renderer(model, particles, width, height):
    return mujoco.Renderer(model, height, width, max_geom=model.ngeom + particles + 1000)


def visible(positions, spacing):
    """Without the particles which are hidden, because there are others in all 26 cells around them"""
    if len(positions) == 0:
        return positions
    cells = np.floor((positions - positions.min(axis=0)) / (1.1 * spacing)).astype(int) + 1
    shape = cells.max(axis=0) + 2
    if np.prod(shape, dtype=float) > 1.0e8:  # some of them are far away
        return positions
    filled = np.zeros(shape, bool)
    filled[tuple(cells.T)] = True
    for axis in range(3):  # afterwards, a cell is only filled if the ones around it are
        filled = filled & np.roll(filled, 1, axis) & np.roll(filled, -1, axis)
    return positions[~filled[tuple(cells.T)]]


def draw(renderer, model, data, positions, spacing, camera=None, color=WATER, soft_particles=0):
    """``data`` has to contain the positions of the bodies, e.g. by ``mujoco.mj_forward``.
    The last ones of the particles, ``soft_particles``, are those of a soft body in the liquid."""
    renderer.update_scene(data, -1 if camera is None else camera)
    scene, matrix, size = renderer.scene, np.eye(3).ravel(), np.full(3, 0.6 * spacing)
    positions = np.asarray(positions, float)
    first_soft = len(positions) - soft_particles
    for group, group_color in ((positions[:first_soft], color), (positions[first_soft:], SOFT)):
        group_color = np.array(group_color, np.float32)
        for position in visible(group, spacing)[:scene.maxgeom - scene.ngeom]:
            mujoco.mjv_initGeom(scene.geoms[scene.ngeom], mujoco.mjtGeom.mjGEOM_SPHERE, size, position, matrix, group_color)
            scene.ngeom += 1
    return renderer.render()


def ffmpeg():
    """That of the package imageio-ffmpeg, if there is one, because others may be without the encoder for H.264."""
    try:
        import imageio_ffmpeg
        return imageio_ffmpeg.get_ffmpeg_exe()
    except ImportError:
        return "ffmpeg"


def write_videos(folder):
    """Draw the states saved by the recorder and write one video for each camera, with one image for each state."""
    with open(os.path.join(folder, "videos.json")) as file:
        task = json.load(file)
    model = mujoco.MjModel.from_binary_path(task["model"])
    with np.load(os.path.join(folder, "states.npz")) as states:
        joints, positions, ends = states["joints"], states["positions"], np.cumsum(states["counts"])
    width, height = task["size"]
    renderer, data = create_renderer(model, int(np.diff(ends, prepend=0).max()), width, height), mujoco.MjData(model)
    writers = {}
    for name in task["cameras"]:
        # without B-frames, so that the video can be cut without encoding it again
        command = [ffmpeg(), "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{width}x{height}",
                   "-r", str(task["fps"]), "-i", "-", "-c:v", "libx264", "-bf", "0", "-crf", "18", "-preset", "veryfast",
                   "-threads", "4", "-pix_fmt", "yuv420p", os.path.join(task["output"], name + ".mp4")]
        writers[name] = subprocess.Popen(command, stdin=subprocess.PIPE)
    for k, qpos in enumerate(joints):
        data.qpos[:] = qpos
        mujoco.mj_forward(model, data)
        water = positions[ends[k - 1] if k else 0:ends[k]]
        for name, writer in writers.items():
            writer.stdin.write(draw(renderer, model, data, water, task["spacing"], name, task["color"], task.get("soft_particles", 0)).tobytes())
    for name, writer in writers.items():
        writer.stdin.close()
        if writer.wait() != 0:
            raise RuntimeError(f"ffmpeg failed for the camera {name}")


if __name__ == "__main__":
    write_videos(sys.argv[1])
