"""Tests of the web GUI's server. From the repository root:

    python3 -m unittest discover -s webapp/tests

The tests that register need a built gmmreg_demo ($GMMREG_DEMO or
C++/build/gmmreg_demo) and are skipped without one.
"""

import http.client
import io
import json
import math
import os
import stat
import struct
import sys
import tempfile
import threading
import time
import unittest
import zipfile
from pathlib import Path

WEBAPP = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(WEBAPP))

from examples import EXAMPLES, load_example  # noqa: E402
from pointio import PointError, format_points, grid_control_points, parse_points  # noqa: E402
from registration import JobQueue, RequestError, Runner, build_config, prepare  # noqa: E402
from server import Server  # noqa: E402

DEMO = os.environ.get("GMMREG_DEMO", WEBAPP.parent / "C++" / "build" / "gmmreg_demo")
RUNNER = Runner(DEMO)
SQUARE = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.5, 0.2]]
LEVEL = {"sigma": 0.5, "max_function_evals": 10}


class PointIoTest(unittest.TestCase):
    def test_text_formats(self):
        want = [[1, 2, 3], [4, 5, 6]]
        for text in ("1 2 3\n4 5 6\n", "x,y,z\n1,2,3\n4,5,6", "# note\n1\t2\t3\r\n\r\n4 5 6 # end",
                     "\ufeff1;2;3\n4;5;6", "1 2 3 0 0 1\n4 5 6 0 0 1"):
            self.assertEqual(parse_points(text.encode()), want, text)

    def test_bad_text(self):
        for text, message in (("1 2\n3", "line 2: 1 columns"), ("1 2\na b", "line 2"),
                              ("1\n2", "2 columns"), ("", "no points"), ("a b\nc d", "line 2"),
                              ("1 nan", "not finite")):
            with self.assertRaisesRegex(PointError, message):
                parse_points(text.encode())

    def test_ply(self):
        header = ("ply\nformat {} 1.0\nelement vertex 2\nproperty uchar tag\nproperty float x\n"
                  "property float y\nproperty float z\nelement face 0\n"
                  "property list uchar int vertex_indices\nend_header\n")
        want = [[1, 2, 3], [4, 5, 6]]
        self.assertEqual(parse_points(header.format("ascii").encode() + b"9 1 2 3\n9 4 5 6\n"), want)
        for fmt, order in (("binary_little_endian", "<"), ("binary_big_endian", ">")):
            body = b"".join(struct.pack(order + "Bfff", 9, *p) for p in want)
            data = header.format(fmt).encode() + body
            self.assertEqual(parse_points(data), want)
            with self.assertRaisesRegex(PointError, "truncated"):
                parse_points(data[:-5])

    def test_format_keeps_precision(self):
        points = [[1 / 3, 1e-20, -math.pi]]
        self.assertEqual(parse_points(format_points(points).encode()), points)

    def test_grid(self):
        grid = grid_control_points(SQUARE, 3)
        self.assertEqual(len(grid), 9)
        self.assertEqual((grid[0], grid[-1]), ([0, 0], [1, 1]))
        with self.assertRaises(PointError):
            grid_control_points([[0, 0], [1, 0]], 3)


class ConfigTest(unittest.TestCase):
    def test_rejects_bad_options(self):
        for method, options in (
                ("nope", {}), ("rigid", {}), ("rigid", {"levels": []}),
                ("rigid", {"levels": [{"sigma": 0, "max_function_evals": 1}]}),
                ("rigid", {"levels": [{"sigma": None, "max_function_evals": 1}]}),
                ("rigid", {"levels": [{"sigma": "1]\n[X]", "max_function_evals": 1}]}),
                ("rigid", {"levels": [{"sigma": 1, "max_function_evals": 1.5}]}),
                ("em_tps", {"anneal": 1.2}), ("em_tps", {"outliers": 3})):
            with self.assertRaises(RequestError):
                build_config(method, options, False)

    def test_rejects_bad_points(self):
        base = {"method": "tps_l2", "model": SQUARE, "scene": SQUARE, "options": {"levels": [LEVEL]}}
        prepare(base)
        for change in ({"model": []}, {"scene": [[1, 2, 3]]}, {"model": [[1, "a"]]},
                       {"model": SQUARE[:3]}, {"control": {"type": "points", "points": [[1, 2, 3]]}},
                       {"model": SQUARE * 1200}):
            with self.assertRaises(RequestError):
                prepare({**base, **change})


class ServerCase(unittest.TestCase):
    """Runs a server on a free port."""

    runner = RUNNER
    timeout = 120

    def setUp(self):
        root = tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.queue = JobQueue(self.runner, root.name, self.timeout)
        self.server = Server(("127.0.0.1", 0), self.queue)
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        self.addCleanup(self.server.server_close)
        self.addCleanup(self.server.shutdown)
        self.addCleanup(self.queue.cancel_all)

    def request(self, method, path, body=None, headers=None):
        connection = http.client.HTTPConnection("127.0.0.1", self.server.server_port, timeout=60)
        try:
            connection.request(method, path, body, headers or {})
            response = connection.getresponse()
            return response.status, response.read()
        finally:
            connection.close()

    def submit(self, **request):
        status, body = self.request("POST", "/api/jobs", json.dumps(request))
        return status, json.loads(body)

    def wait(self, job_id):
        while True:
            job = json.loads(self.request("GET", f"/api/jobs/{job_id}")[1])
            if job["state"] in ("done", "failed", "cancelled"):
                return job
            time.sleep(0.05)


class HttpTest(ServerCase):
    def test_static_and_errors(self):
        for path in ("/", "/app.js", "/viewer.js", "/style.css", "/api/info"):
            self.assertEqual(self.request("GET", path)[0], 200, path)
        for path in ("/../server.py", "/server.py", "/api/jobs/00", "/api/examples/nope"):
            self.assertEqual(self.request("GET", path)[0], 404, path)
        self.assertEqual(self.request("POST", "/api/jobs", "{")[0], 400)

    def test_examples_load(self):
        for key in EXAMPLES:
            self.assertEqual(self.request("GET", f"/api/examples/{key}")[0], 200, key)

    def test_refuses_other_sites(self):
        self.assertEqual(self.request("GET", "/api/info", headers={"Host": "evil.example"})[0], 403)
        self.assertEqual(self.request("POST", "/api/jobs", "{}",
                                      {"Origin": "http://evil.example"})[0], 403)


class FakeDemoTest(ServerCase):
    """Failure, cancelling and the time limit, with a stand-in for gmmreg_demo."""

    timeout = 1

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        demo = Path(folder.name) / "demo"
        demo.write_text(f"#!{sys.executable}\n"
                        "import sys, time\n"
                        "if len(sys.argv) < 3: sys.exit('Usage: demo')\n"
                        "if sys.argv[2] == 'rigid': sys.exit('went wrong')\n"
                        "time.sleep(60)\n")
        demo.chmod(demo.stat().st_mode | stat.S_IXUSR)
        self.runner = Runner(demo, "native")
        self.assertIsNone(self.runner.error)
        super().setUp()
        self.job = {"model": SQUARE, "scene": SQUARE, "options": {"levels": [LEVEL]}}

    def test_failure(self):
        job = self.wait(self.submit(method="rigid", **self.job)[1]["id"])
        self.assertEqual(job["state"], "failed")
        self.assertIn("went wrong", job["log"])

    def test_cancel_running_and_queued(self):
        first = self.submit(method="tps_l2", **self.job)[1]["id"]
        second = self.submit(method="tps_l2", **self.job)[1]["id"]
        for job_id in (second, first):
            self.assertEqual(self.request("DELETE", f"/api/jobs/{job_id}")[0], 200)
        for job_id in (first, second):
            self.assertEqual(self.wait(job_id)["state"], "cancelled")

    def test_time_limit(self):
        job = self.wait(self.submit(method="tps_l2", **self.job)[1]["id"])
        self.assertEqual(job["state"], "failed")
        self.assertIn("time limit", job["error"])


@unittest.skipIf(RUNNER.error, RUNNER.error)
class RegistrationTest(ServerCase):
    def register(self, **request):
        status, reply = self.submit(**request)
        self.assertEqual(status, 201, reply)
        job = self.wait(reply["id"])
        self.assertEqual(job["state"], "done", f"{job['error']}\n{job['log']}")
        return job

    def example(self, key, **changes):
        example = load_example(key)
        control = example["control"]
        request = {"method": example["method"], "options": example["options"],
                   "model": example["model"]["points"], "scene": example["scene"]["points"],
                   "control": {"type": "points", "points": control["points"]} if control else {}}
        return {**request, **changes}

    def test_rigid_recovers_the_road_rotation(self):
        # The road example is rotated by a known 60 degrees, with outliers.
        matrix = self.register(**self.example("road"))["result"]["matrix"]
        angle = math.degrees(math.atan2(matrix[1][0], matrix[0][0]))
        self.assertAlmostEqual(abs(angle), 60, delta=1)

    def test_rigid_matrix_maps_model_to_result_3d(self):
        request = self.example("bunny")
        result = self.register(**request)["result"]
        for p, q in list(zip(request["model"], result["transformed"]))[::500]:
            for row, value in zip(result["matrix"], q):
                self.assertAlmostEqual(sum(a * b for a, b in zip(row, p + [1])), value, places=5)

    def test_every_nonrigid_method_aligns_the_fish(self):
        em = {"normalize": 1, "outliers": 1, "sigma": 0.5, "beta": 1, "lambda": 1, "anneal": 0.97,
              "max_iter": 80, "max_em_iter": 8}
        request = self.example("fish")
        scene = request["scene"]

        def error(points):
            return sum(min(math.dist(p, q) for q in scene) for p in points) / len(points)

        for method in ("tps_l2", "tps_kc", "grbf_l2", "grbf_kc", "em_tps", "em_grbf"):
            with self.subTest(method):
                options = em if method.startswith("em_") else request["options"]
                result = self.register(**{**request, "method": method, "options": options})["result"]
                self.assertLess(error(result["transformed"]), 0.3 * error(request["model"]))

    def test_grid_control_points_and_archive(self):
        job = self.register(**self.example("face", control={"type": "grid", "per_axis": 4}))
        self.assertEqual(len(job["result"]["control"]), 64)
        status, body = self.request("GET", f"/api/jobs/{job['id']}/archive.zip")
        self.assertEqual(status, 200)
        names = {Path(n).name for n in zipfile.ZipFile(io.BytesIO(body)).namelist()}
        self.assertLessEqual({"config.toml", "model.txt", "scene.txt", "ctrl_pts.txt",
                              "transformed_model.txt", "final_tps.txt"}, names)


if __name__ == "__main__":
    unittest.main()
