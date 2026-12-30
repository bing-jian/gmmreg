# Legacy files

These files are kept for reference. They are not built, tested or maintained.

- `README.txt`: the original 2008 readme, with the acknowledgments and related links.
- `cpp/readme.txt`: the original readme of the C++ directory.
- `cpp/gmmreg_mex.cpp`: a MATLAB MEX gateway that calls `gmmreg_api`.
- `cpp/pygmmreg.cpp`, `cpp/setup.py`: a Python 2 extension (distutils) that calls `gmmreg_api`. For Python, see [gmmreg-python](https://github.com/bing-jian/gmmreg-python).
- `cpp/gmmreg.cd`, `cpp/class_diagram.jpg`: a Visual Studio class diagram of the old class layout.
- `cpp/Makefile`: Docker helper targets, superseded by the top-level `Makefile`.

The current C++ code is in [`C++`](../C++); see [`docs/building.md`](../docs/building.md) to build it.
