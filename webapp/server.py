#!/usr/bin/env python3
"""A local web GUI for gmmreg. Needs only Python 3.8+ and a built gmmreg_demo.

    python3 webapp/server.py        then open http://localhost:8765
"""

import argparse
import json
import os
import re
import signal
import sys
import tempfile
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

from examples import EXAMPLES, list_examples, load_example
from pointio import PointError, parse_points
from registration import IMAGE, JobQueue, RequestError, Runner

HERE = Path(__file__).resolve().parent
STATIC = {
    "/": ("index.html", "text/html; charset=utf-8"),
    "/style.css": ("style.css", "text/css; charset=utf-8"),
    "/app.js": ("app.js", "text/javascript; charset=utf-8"),
    "/viewer.js": ("viewer.js", "text/javascript; charset=utf-8"),
}
MAX_BODY = 64 * 1024 * 1024
LOCAL_NAMES = {"localhost", "127.0.0.1", "::1"}


class Server(ThreadingHTTPServer):
    daemon_threads = True

    def __init__(self, address, queue, check_host=True):
        self.queue = queue
        self.check_host = check_host
        super().__init__(address, Handler)


class Handler(BaseHTTPRequestHandler):
    server_version = "gmmreg-webapp"
    protocol_version = "HTTP/1.1"

    def do_GET(self):
        self._handle(self._get)

    def do_POST(self):
        self._handle(self._post)

    def do_DELETE(self):
        self._handle(self._delete)

    def _handle(self, route):
        try:
            if self._allowed():
                route(urlsplit(self.path))
        except (RequestError, PointError) as e:
            self._json({"error": str(e)}, 400)
        except (BrokenPipeError, ConnectionResetError):
            pass

    def _allowed(self):
        """Keeps other web sites from using this server through the browser."""
        try:
            host = urlsplit("//" + self.headers.get("Host", "")).hostname
        except ValueError:
            host = None
        origin = self.headers.get("Origin")
        same_origin = origin is None or urlsplit(origin).netloc == self.headers.get("Host")
        if same_origin and (not self.server.check_host or host in LOCAL_NAMES):
            return True
        self.close_connection = True  # the body, if any, is left unread
        self._json({"error": "Forbidden."}, 403)
        return False

    def _get(self, url):
        if url.path in STATIC:
            name, kind = STATIC[url.path]
            return self._send((HERE / "static" / name).read_bytes(), kind)
        if url.path == "/api/info":
            runner = self.server.queue.runner
            return self._json({"runner": runner.mode, "error": runner.error,
                               "examples": list_examples()})
        match = re.fullmatch(r"/api/examples/(\w+)", url.path)
        if match and match[1] in EXAMPLES:
            return self._json(load_example(match[1]))
        match = re.fullmatch(r"/api/jobs/([0-9a-f]+)(/archive\.zip)?", url.path)
        job = match and self.server.queue.get(match[1])
        if not job:
            return self._json({"error": "Not found."}, 404)
        if not match[2]:
            return self._json(job.status())
        if job.state != "done":
            return self._json({"error": "The registration has not finished."}, 409)
        return self._send(job.archive(), "application/zip",
                          {"Content-Disposition":
                           f'attachment; filename="gmmreg_{job.method}.zip"'})

    def _post(self, url):
        body = self._body()
        if body is None:
            return None
        if url.path == "/api/parse":
            name = parse_qs(url.query).get("name", ["file"])[0]
            return self._json({"name": name, "points": parse_points(body, name)})
        if url.path == "/api/jobs":
            try:
                request = json.loads(body)
            except (ValueError, RecursionError):
                raise RequestError("The request is not valid JSON.") from None
            return self._json({"id": self.server.queue.submit(request).id}, 201)
        return self._json({"error": "Not found."}, 404)

    def _delete(self, url):
        match = re.fullmatch(r"/api/jobs/([0-9a-f]+)", url.path)
        job = match and self.server.queue.get(match[1])
        if not job:
            return self._json({"error": "Not found."}, 404)
        job.cancel()
        return self._json({"id": job.id})

    def _body(self):
        length = self.headers.get("Content-Length", "")
        if length.isdigit() and int(length) <= MAX_BODY:
            return self.rfile.read(int(length))
        self.close_connection = True
        self._json({"error": f"The upload is larger than {MAX_BODY >> 20} MB."}, 413)
        return None

    def _json(self, value, status=200):
        self._send(json.dumps(value).encode(), "application/json", status=status)

    def _send(self, body, kind, headers=None, status=200):
        self.send_response(status)
        self.send_header("Content-Type", kind)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Content-Security-Policy",
                         "default-src 'self'; img-src 'self' data:; frame-ancestors 'none'; base-uri 'none'")
        for key, value in (headers or {}).items():
            self.send_header(key, value)
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, format, *args):
        pass


def main():
    parser = argparse.ArgumentParser(description="A local web GUI for gmmreg.")
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--host", default="127.0.0.1",
                        help="address to listen on. There is no login: with anything but the "
                             "default, everyone who can reach it can run registrations")
    parser.add_argument("--demo", default=os.environ.get(
        "GMMREG_DEMO", HERE.parent / "C++" / "build" / "gmmreg_demo"),
        help="the gmmreg_demo executable (default: $GMMREG_DEMO or C++/build/gmmreg_demo)")
    parser.add_argument("--runner", choices=("auto", "native", "docker"), default="auto",
                        help="run gmmreg_demo directly or in Docker (default: directly if it "
                             "starts, else in Docker)")
    parser.add_argument("--image", default=IMAGE, help="Docker image to run it in")
    parser.add_argument("--timeout", type=float, default=600,
                        help="time limit of a registration, in seconds (default 600)")
    parser.add_argument("--open", action="store_true", help="open the page in a browser")
    args = parser.parse_args()

    runner = Runner(args.demo, args.runner, args.image)
    if runner.error:
        print(f"Warning: {runner.error}", file=sys.stderr)
    else:
        print(f"Running {runner.demo} " +
              ("directly." if runner.mode == "native" else f"in {runner.image}."))
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))
    with tempfile.TemporaryDirectory(prefix="gmmreg-webapp-") as root:
        queue = JobQueue(runner, root, args.timeout)
        try:
            server = Server((args.host, args.port), queue,
                            check_host=args.host in LOCAL_NAMES)
        except OSError as e:
            sys.exit(f"Cannot listen on {args.host}:{args.port}: {e.strerror}. Try --port.")
        url = f"http://localhost:{args.port}" if args.host in LOCAL_NAMES else \
            f"http://{args.host}:{args.port}"
        print(f"gmmreg GUI at {url} (Ctrl+C to stop)", flush=True)
        if args.open:
            threading.Timer(0.3, webbrowser.open, [url]).start()
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            queue.cancel_all()


if __name__ == "__main__":
    main()
