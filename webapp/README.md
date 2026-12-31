# gmmreg in the browser

A local web page for running `gmmreg_demo`: open two point sets, choose a method and its settings, and watch the model move onto the scene. The server needs only Python 3.8 or newer, with no packages to install.

## Start it

From the repository root, build `gmmreg_demo` (see [`docs/building.md`](../docs/building.md) for other ways):

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/C++:/workspace/C++" \
  ghcr.io/bing-jian/gmmreg-builder:latest \
  bash -c "cmake -B build -S . -DCMAKE_BUILD_TYPE=Release &&
           cmake --build build --parallel \$(nproc) --target gmmreg_demo"
```

`make demo` runs the same command. Repeat it after changing or pulling C++ code: it recompiles only what changed, and a running server uses the new executable from the next run on.

Then start the server and open http://localhost:8765:

```bash
python3 webapp/server.py          # or: make gui
```

If the executable does not start on your system (it needs glibc 2.38 when built as above), the server runs it in the `gmmreg-builder` image instead. `--runner native` or `--runner docker` forces one of the two; `--demo` names another executable. See `--help` for the rest.

## Use it

- **Point sets.** Pick an example from `C++/testdata`, or open your own files: text (`.txt`, `.csv`, `.xyz`, one point per line, 2 or 3 coordinates; further columns are ignored) or PLY. The limit is 200,000 points each.
- **Method and settings.** All seven methods, with the keys of the [configuration file](../docs/building.md#configuration-files). For TPS and GRBF, the control points can be the model points, a regular grid over the model, or a file. Use a grid for large models: every model point as a control point gets slow and needs much memory.
- **Result.** The slider moves the model between its start and its registered position. This is for viewing only and is not the optimizer's path. The median distance to the nearest scene point is a rough guide to the fit, not an accuracy: a wrong alignment can also bring points close together.
- **Save config and all files** gives a zip with the inputs, `config.toml` and outputs, ready for `gmmreg_demo config.toml <method>`.

`single_precision`, `gpu` and initial parameters are not offered on the page.

The server listens only on your own machine and has no login. `--host` opens it to the network, and then anyone who can reach it can run registrations on it. Runs go one at a time, each with a time limit (`--timeout`, 600 s by default), and their files are deleted when the server stops.

## Tests

```bash
python3 -m unittest discover -s webapp/tests
```

The tests that register are skipped if there is no `gmmreg_demo` to run. The page itself has no automated tests.
