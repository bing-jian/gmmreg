"""Validating a registration request, writing its config and running gmmreg_demo."""

import io
import json
import math
import os
import shutil
import subprocess
import threading
import time
import uuid
import zipfile
from pathlib import Path

from pointio import PointError, check_points, format_points, grid_control_points

METHODS = ("rigid", "tps_l2", "tps_kc", "grbf_l2", "grbf_kc", "em_tps", "em_grbf")
IMAGE = "ghcr.io/bing-jian/gmmreg-builder:latest"

# gmmreg allocates dense matrices of these sizes (8 bytes per entry), and
# factorizes one of control points x control points.
MAX_CTRL_PTS = 5_000
MAX_BASIS_ENTRIES = 50_000_000
MAX_EM_ENTRIES = 100_000_000

# Output files that a run may write, for the archive.
OUTPUTS = ("transformed_model.txt", "output.json", "final_rigid.txt", "final_rigid_matrix.txt",
           "final_affine.txt", "final_tps.txt", "final_grbf.txt", "final_params.txt")


class RequestError(ValueError):
    """An invalid request; the message is for the user."""


def _number(options, key, default, low, high, integer=False, above=False):
    value = options.get(key, default)
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise RequestError(f"'{key}' must be a number.")
    if integer and value != int(value):
        raise RequestError(f"'{key}' must be a whole number.")
    if value > high or value < low or (above and value == low):
        bound = "greater than" if above else "at least"
        raise RequestError(f"'{key}' must be {bound} {low:g} and at most {high:g}.")
    return int(value) if integer else float(value)


def _flag(options, key, default):
    value = options.get(key, default)
    if value not in (0, 1):  # also accepts False and True
        raise RequestError(f"'{key}' must be on or off.")
    return int(value)


def _toml(value):
    if isinstance(value, str):
        return f'"{value}"'  # only the fixed file names below
    if isinstance(value, list):
        return "[" + ", ".join(map(_toml, value)) + "]"
    return repr(value)


def build_config(method, options, has_ctrl_pts):
    """The TOML config for a run, from checked options. Paths are relative."""
    if method not in METHODS:
        raise RequestError(f"Unknown method '{method}'.")
    if not isinstance(options, dict):
        raise RequestError("'options' must be an object.")
    files = {"model": "./model.txt", "scene": "./scene.txt"}
    if has_ctrl_pts:
        files["ctrl_pts"] = "./ctrl_pts.txt"
    files["transformed_model"] = "./transformed_model.txt"
    files["output_json"] = "./output.json"
    section = {"normalize": _flag(options, "normalize", 1)}

    if method.startswith("em_"):
        files["final_params"] = "./final_params.txt"
        name = "GMMREG_EM"
        section["outliers"] = _flag(options, "outliers", 1)
        section["sigma"] = _number(options, "sigma", 0.5, 0, 1e6, above=True)
        if method == "em_grbf":
            section["beta"] = _number(options, "beta", 1, 0, 1e6, above=True)
        section["lambda"] = _number(options, "lambda", 1, 0, 1e6)
        section["anneal"] = _number(options, "anneal", 0.97, 0, 1, above=True)
        section["tol"] = _number(options, "tol", 1e-18, 0, 1)
        section["emtol"] = _number(options, "emtol", 1e-15, 0, 1)
        section["max_iter"] = _number(options, "max_iter", 80, 1, 10_000, integer=True)
        section["max_em_iter"] = _number(options, "max_em_iter", 8, 1, 10_000, integer=True)
    else:
        name = "GMMREG_OPT"
        levels = options.get("levels")
        if not isinstance(levels, list) or not 1 <= len(levels) <= 10:
            raise RequestError("Need between 1 and 10 levels.")
        if not all(isinstance(level, dict) for level in levels):
            raise RequestError("Each level must be an object.")
        section["level"] = len(levels)
        section["sigma"] = [_number(v, "sigma", None, 0, 1e6, above=True) for v in levels]
        section["max_function_evals"] = [
            _number(v, "max_function_evals", None, 1, 100_000, integer=True) for v in levels]
        if method == "rigid":
            files["final_rigid"] = "./final_rigid.txt"
            files["final_rigid_matrix"] = "./final_rigid_matrix.txt"
        else:
            section["lambda"] = [_number(v, "lambda", 0, 0, 1e6) for v in levels]
        if method.startswith("tps_"):
            files["final_affine"] = "./final_affine.txt"
            files["final_tps"] = "./final_tps.txt"
            section["fix_affine"] = [_flag(v, "fix_affine", 0) for v in levels]
        if method.startswith("grbf_"):
            files["final_grbf"] = "./final_grbf.txt"
            section["beta"] = _number(options, "beta", 1, 0, 1e6, above=True)

    lines = []
    for title, values in (("FILES", files), (name, section)):
        lines.append(f"[{title}]")
        lines += [f"{key} = {_toml(value)}" for key, value in values.items()]
        lines.append("")
    return "\n".join(lines)


def prepare(request):
    """Checks a request; returns (method, config text, {file name: points})."""
    if not isinstance(request, dict):
        raise RequestError("The request must be a JSON object.")
    method = request.get("method")
    if method not in METHODS:
        raise RequestError(f"Unknown method '{method}'.")
    try:
        model = check_points(request.get("model"), "model")
        scene = check_points(request.get("scene"), "scene")
        if len(model[0]) != len(scene[0]):
            raise RequestError(f"The model is {len(model[0])}D but the scene is "
                               f"{len(scene[0])}D.")
        ctrl_pts = None
        if method != "rigid":
            ctrl_pts = _control_points(request.get("control") or {}, model)
    except PointError as e:
        raise RequestError(str(e)) from None
    if method != "rigid":
        count = len(ctrl_pts or model)
        if count > MAX_CTRL_PTS or count * len(model) > MAX_BASIS_ENTRIES:
            raise RequestError(f"{count} control points for {len(model)} model points need too "
                               "much memory and time. Use a grid of control points.")
        if count <= len(model[0]) + 1:
            raise RequestError(f"Need more than {len(model[0]) + 1} control points.")
    if method.startswith("em_") and len(model) * len(scene) > MAX_EM_ENTRIES:
        raise RequestError("The point sets are too large for the EM methods. Use a TPS or GRBF "
                           "method instead.")
    config = build_config(method, request.get("options") or {}, ctrl_pts is not None)
    points = {"model.txt": model, "scene.txt": scene}
    if ctrl_pts:
        points["ctrl_pts.txt"] = ctrl_pts
    return method, config, points


def _control_points(control, model):
    if not isinstance(control, dict):
        raise RequestError("'control' must be an object.")
    kind = control.get("type", "model")
    if kind == "model":
        return None  # gmmreg's default
    if kind == "grid":
        return grid_control_points(model, _number(control, "per_axis", 5, 2, 15, integer=True))
    if kind == "points":
        points = check_points(control.get("points"), "control point set")
        if len(points[0]) != len(model[0]):
            raise RequestError(f"The control points are {len(points[0])}D but the model is "
                               f"{len(model[0])}D.")
        return points
    raise RequestError(f"Unknown control point type '{kind}'.")


class Runner:
    """Starts gmmreg_demo, directly or in the builder's Docker image."""

    def __init__(self, demo, mode="auto", image=IMAGE):
        self.demo = Path(demo).resolve()
        self.image = image
        self.error = None
        self.mode = None
        if not self.demo.is_file():
            self.error = f"{self.demo} does not exist. Build it first (see webapp/README.md)."
            return
        native_error = self._probe_native() if mode in ("auto", "native") else None
        if mode in ("auto", "native") and native_error is None:
            self.mode = "native"
            return
        docker_error = self._probe_docker() if mode in ("auto", "docker") else None
        if mode in ("auto", "docker") and docker_error is None:
            self.mode = "docker"
            return
        self.error = "Cannot run gmmreg_demo. " + " ".join(
            f"{how}: {why}" for how, why in (("Directly", native_error), ("In Docker", docker_error))
            if why)

    def _probe_native(self):
        try:
            # Without arguments it prints its usage; if the system's libraries
            # are too old, the loader's error appears instead.
            p = subprocess.run([str(self.demo)], capture_output=True, text=True, timeout=20)
        except (OSError, subprocess.TimeoutExpired) as e:
            return f"{e}."
        if "Usage:" in p.stderr:
            return None
        return (p.stderr.strip().splitlines() or ["it did not start"])[-1] + "."

    def _probe_docker(self):
        if not shutil.which("docker"):
            return "docker is not installed."
        try:
            p = subprocess.run(["docker", "image", "inspect", "--format", "ok", self.image],
                               capture_output=True, text=True, timeout=20)
        except (OSError, subprocess.TimeoutExpired) as e:
            return f"{e}."
        if p.returncode == 0:
            return None
        reason = (p.stderr.strip().splitlines() or ["image not found"])[-1]
        return f"{reason} (try: docker pull {self.image})."

    def command(self, directory, method, container):
        if self.mode == "native":
            return [str(self.demo), "config.toml", method]
        command = ["docker", "run", "--rm", "--name", container, "--network", "none",
                   "--user", f"{os.getuid()}:{os.getgid()}"]
        if os.environ.get("OMP_NUM_THREADS"):
            command += ["-e", "OMP_NUM_THREADS"]
        return command + [
            "--mount", f"type=bind,source={self.demo},target=/gmmreg_demo,readonly",
            "--mount", f"type=bind,source={directory},target=/job", "-w", "/job",
            self.image, "/gmmreg_demo", "config.toml", method]


class Job:
    """One registration, run on its own thread."""

    def __init__(self, runner, root, request, timeout):
        self.id = uuid.uuid4().hex
        self.method, config, points = prepare(request)
        self.runner = runner
        self.timeout = timeout
        self.directory = Path(root) / self.id
        self.directory.mkdir()
        for name, rows in points.items():
            (self.directory / name).write_text(format_points(rows))
        (self.directory / "config.toml").write_text(config)
        self.control = points.get("ctrl_pts.txt")
        self.count = len(points["model.txt"])
        self.state = "queued"
        self.error = None
        self.log = ""
        self.result = None
        self._process = None
        self._cancelled = False
        self._lock = threading.Lock()

    @property
    def finished(self):
        return self.state in ("done", "failed", "cancelled")

    @property
    def _container(self):
        return f"gmmreg-webapp-{self.id}"

    def run(self):
        try:
            self._run()
        except Exception as e:  # keep the job from staying "running" forever
            self._finish("failed", f"Unexpected error: {e}")

    def _run(self):
        start = time.monotonic()
        with self._lock:
            if self._cancelled:
                self.state = "cancelled"
                return
            self._process = subprocess.Popen(
                self.runner.command(self.directory, self.method, self._container),
                cwd=self.directory, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT, text=True, errors="replace")
            self.state = "running"
        timed_out = False
        try:
            self.log, _ = self._process.communicate(timeout=self.timeout)
        except subprocess.TimeoutExpired:
            timed_out = True
            self._kill()
            self.log, _ = self._process.communicate()
        if self._cancelled:
            self._finish("cancelled")
        elif timed_out:
            self._finish("failed", f"Stopped after the time limit of {self.timeout:g} s.")
        elif self._process.returncode != 0:
            self._finish("failed", f"gmmreg_demo exited with code {self._process.returncode}.")
        else:
            self._read_result(time.monotonic() - start)

    def _finish(self, state, error=None):
        self.error = error
        self.state = state  # last: pollers read the rest once this is set

    def _read_result(self, wall_seconds):
        try:
            output = json.loads((self.directory / "output.json").read_text())
            transformed = check_points(output["transformed_model"], "registered model")
            if len(transformed) != self.count:
                raise ValueError("wrong number of points")
            result = {
                "transformed": transformed,
                "control": self.control,
                "elapsed_ms": output["elapsed_time_in_ms"],
                "init_ms": output["initialization_time_in_ms"],
                "wall_ms": wall_seconds * 1000,
            }
            if self.method == "rigid":
                text = (self.directory / "final_rigid_matrix.txt").read_text()
                result["matrix"] = [[float(v) for v in row.split()]
                                    for row in text.splitlines() if row.strip()]
        except (OSError, ValueError, KeyError, TypeError) as e:
            self._finish("failed", f"The registration did not give a usable result ({e}). "
                                   "Try other settings, such as a larger sigma.")
            return
        self.result = result
        self._finish("done")

    def cancel(self):
        with self._lock:
            if self.finished:
                return
            self._cancelled = True
            if self._process is None:
                self.state = "cancelled"
                return
        self._kill()

    def _kill(self):
        if self.runner.mode == "docker":
            # Killing the docker client leaves the container running. The
            # container may not exist yet, so retry until the client exits.
            for _ in range(50):
                subprocess.run(["docker", "kill", self._container], capture_output=True)
                try:
                    self._process.wait(timeout=0.2)
                    return
                except subprocess.TimeoutExpired:
                    pass
        if self._process.poll() is None:
            self._process.kill()

    def status(self):
        state = self.state
        reply = {"id": self.id, "state": state, "error": self.error, "log": self.log}
        if state == "done":
            reply["result"] = self.result
        return reply

    def archive(self):
        """A zip of the inputs, config and outputs: enough to rerun it."""
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as z:
            for name in ("config.toml", "model.txt", "scene.txt", "ctrl_pts.txt", *OUTPUTS):
                path = self.directory / name
                if path.is_file():
                    z.write(path, f"gmmreg_{self.method}/{name}")
            z.writestr(f"gmmreg_{self.method}/README.txt",
                       "To rerun this registration, from this folder:\n"
                       f"  gmmreg_demo config.toml {self.method}\n")
        return buffer.getvalue()


class JobQueue:
    """Runs jobs one at a time (each uses all cores) and keeps the latest."""

    def __init__(self, runner, root, timeout=600, keep=20):
        self.runner, self.root, self.timeout, self.keep = runner, root, timeout, keep
        self._jobs = {}
        self._lock = threading.Lock()
        self._turn = threading.Lock()

    def submit(self, request):
        if self.runner.error:
            raise RequestError(self.runner.error)
        job = Job(self.runner, self.root, request, self.timeout)
        with self._lock:
            self._jobs[job.id] = job
            finished = [j for j in self._jobs.values() if j.finished]
            for old in finished[:max(0, len(self._jobs) - self.keep)]:
                del self._jobs[old.id]
                shutil.rmtree(old.directory, ignore_errors=True)
        threading.Thread(target=self._run, args=(job,), daemon=True).start()
        return job

    def _run(self, job):
        with self._turn:
            job.run()

    def get(self, job_id):
        with self._lock:
            return self._jobs.get(job_id)

    def cancel_all(self):
        with self._lock:
            jobs = list(self._jobs.values())
        for job in reversed(jobs):  # queued ones first, so none starts
            job.cancel()
