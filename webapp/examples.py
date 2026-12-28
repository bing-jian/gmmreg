"""The examples offered in the GUI, all from C++/testdata."""

from pathlib import Path

from pointio import parse_points

TESTDATA = Path(__file__).resolve().parent.parent / "C++" / "testdata"


def _levels(sigma, evals, lam=0.0):
    return [{"sigma": s, "max_function_evals": e, "lambda": lam, "fix_affine": 0}
            for s, e in zip(sigma, evals)]


# As in C++/golden/golden_cases.cc.
_RIGID = {"normalize": 1, "levels": _levels([0.5, 0.2, 0.1, 0.05], [100] * 4)}
_NONRIGID = {"normalize": 1, "levels": _levels([0.3, 0.2, 0.1, 0.05], [100, 200, 300, 400], 0.001)}
_LOUNGE = {"normalize": 0, "levels": _levels([0.1, 0.05], [20, 20])}

# id: (label, method, model, scene, control points, options)
EXAMPLES = {
    "fish": ("Fish, 2D non-rigid", "tps_l2", "fish_data/fish_X.txt", "fish_data/fish_Y.txt",
             "fish_data/fish_ctrl_pts.txt", _NONRIGID),
    "fish_partial": ("Fish with missing parts, 2D non-rigid", "tps_l2",
                     "fish_data/fish_X_nohead.txt", "fish_data/fish_Y_notail.txt",
                     "fish_data/fish_ctrl_pts.txt",
                     # fish_partial.toml
                     {"normalize": 1, "levels": [
                         {"sigma": s, "max_function_evals": e, "lambda": lam, "fix_affine": 0}
                         for s, e, lam in ((0.3, 100, 0.1), (0.2, 200, 0.02),
                                           (0.1, 300, 0.01), (0.05, 400, 0.02))]}),
    "fish_outliers": ("Fish with outliers, 2D non-rigid", "tps_l2", "fish_data/fish_X.txt",
                      "synthetic_data/fish_outliers_scene.txt", None, _NONRIGID),
    "face": ("Face, 3D non-rigid", "tps_l2", "face_data/face_X.txt", "face_data/face_Y.txt",
             "face_data/face_ctrl_pts.txt", _NONRIGID),
    "neuropal": ("C. elegans neurons across two worms, 3D non-rigid", "tps_l2",
                 "neuropal_data/sub-38-YAaDV.txt", "neuropal_data/sub-64-YAaDV.txt", None,
                 _NONRIGID),
    "road": ("Road rotated 60° with outliers, 2D rigid", "rigid", "cmu_road_data.txt",
             "road_data/road_60_outliers_scene.txt", None, _RIGID),
    "bunny": ("Stanford bunny, neighbouring scans, 3D rigid", "rigid", "bunny_data/bun000.txt",
              "bunny_data/bun045.txt", None, _RIGID),
    "dragon": ("Stanford dragon, scans 24° apart, 3D rigid", "rigid", "dragon_data/view_0.txt",
               "dragon_data/view_24.txt", None, _RIGID),
    "lounge": ("Stanford lounge, RGB-D frames, 3D rigid", "rigid", "lounge_data/frame_00001.txt",
               "lounge_data/frame_00006.txt", None, _LOUNGE),
}


def list_examples():
    return [{"id": key, "label": value[0]} for key, value in EXAMPLES.items()]


def load_example(key):
    label, method, model, scene, control, options = EXAMPLES[key]

    def load(path):
        return {"name": Path(path).name, "points": parse_points((TESTDATA / path).read_bytes(), path)}

    return {"id": key, "label": label, "method": method, "options": options,
            "model": load(model), "scene": load(scene),
            "control": load(control) if control else None}
