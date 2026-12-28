"""Reading and writing point sets, using only the standard library."""

import math
import re
import struct

MAX_POINTS = 200_000


class PointError(ValueError):
    """A point set that cannot be read or used; the message is for the user."""


def check_points(points, what="point set"):
    """Validates a list of 2D or 3D points and returns it as lists of floats."""
    if not isinstance(points, list) or not points:
        raise PointError(f"The {what} has no points.")
    if len(points) > MAX_POINTS:
        raise PointError(f"The {what} has {len(points)} points; the limit is {MAX_POINTS}.")
    dim = len(points[0]) if isinstance(points[0], list) else 0
    if dim not in (2, 3):
        raise PointError(f"The {what} must have 2 or 3 coordinates per point.")
    checked = []
    for i, p in enumerate(points, 1):
        if not isinstance(p, list) or len(p) != dim:
            raise PointError(f"Point {i} of the {what} does not have {dim} coordinates.")
        try:
            row = [float(v) for v in p]
        except (TypeError, ValueError):
            raise PointError(f"Point {i} of the {what} is not numeric.") from None
        if not all(map(math.isfinite, row)):
            raise PointError(f"Point {i} of the {what} is not finite.")
        checked.append(row)
    return checked


def parse_points(data, name="file"):
    """Parses the bytes of a text (.txt, .csv, .xyz) or PLY point set.

    Text files have one point per line. With more than three columns, the
    first three are used (the others are often normals or colors).
    """
    if data[:4] in (b"ply\n", b"ply\r"):
        return check_points(_parse_ply(data, name), name)
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise PointError(f"{name} is neither text nor PLY.") from None
    points = []
    columns = None
    for number, line in enumerate(text.splitlines(), 1):
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        fields = [f for f in re.split(r"[\s,;]+", line) if f]
        try:
            row = [float(f) for f in fields]
        except ValueError:
            if not points and columns is None:
                columns = 0  # one header line, as in "x,y,z"
                continue
            raise PointError(f"{name}, line {number}: not a row of numbers.") from None
        if not columns:
            columns = len(row)
            if columns < 2:
                raise PointError(f"{name}, line {number}: need at least 2 columns.")
        if len(row) != columns:
            raise PointError(
                f"{name}, line {number}: {len(row)} columns, but earlier lines have {columns}.")
        points.append(row[:3])
    return check_points(points, name)


_PLY_TYPES = {
    "char": "b", "int8": "b", "uchar": "B", "uint8": "B",
    "short": "h", "int16": "h", "ushort": "H", "uint16": "H",
    "int": "i", "int32": "i", "uint": "I", "uint32": "I",
    "float": "f", "float32": "f", "double": "d", "float64": "d",
}


def _parse_ply(data, name):
    end = re.search(rb"^end_header\r?\n", data, re.MULTILINE)
    if not end:
        raise PointError(f"{name}: the PLY header has no end_header line.")
    fmt, count, properties, element = None, None, [], None
    for line in data[:end.start()].decode("ascii", "replace").splitlines():
        words = line.split()
        if words[:1] == ["format"] and len(words) > 1:
            fmt = words[1]
        elif words[:1] == ["element"] and len(words) == 3:
            if element is None and words[1] != "vertex":
                raise PointError(f"{name}: the first PLY element must be 'vertex'.")
            element = words[1]
            if element == "vertex":
                count = int(words[2]) if words[2].isdigit() else None
        elif words[:1] == ["property"] and element == "vertex":
            if len(words) != 3 or words[1] not in _PLY_TYPES:
                raise PointError(f"{name}: unsupported PLY vertex property '{line.strip()}'.")
            properties.append((words[2], _PLY_TYPES[words[1]]))
    names = [p[0] for p in properties]
    if count is None or not {"x", "y", "z"} <= set(names):
        raise PointError(f"{name}: the PLY file has no vertices with x, y and z.")
    if count > MAX_POINTS:
        raise PointError(f"{name} has {count} points; the limit is {MAX_POINTS}.")
    xyz = [names.index(axis) for axis in "xyz"]
    body = data[end.end():]
    try:
        if fmt == "ascii":
            rows = [line.split() for line in body.splitlines()[:count]]
            points = [[float(row[i]) for i in xyz] for row in rows]
        elif fmt in ("binary_little_endian", "binary_big_endian"):
            order = "<" if fmt == "binary_little_endian" else ">"
            record = struct.Struct(order + "".join(p[1] for p in properties))
            points = [[float(row[i]) for i in xyz]
                      for row in record.iter_unpack(body[:record.size * count])]
        else:
            raise PointError(f"{name}: unknown PLY format '{fmt}'.")
    except (IndexError, ValueError, struct.error) as e:
        if isinstance(e, PointError):
            raise
        raise PointError(f"{name}: the PLY vertices are truncated or malformed.") from None
    if len(points) != count:
        raise PointError(f"{name}: the PLY vertices are truncated.")
    # Range scans mark missing samples with NaN.
    return [p for p in points if all(map(math.isfinite, p))]


def format_points(points):
    """One point per line, in full precision, as gmmreg_demo reads them."""
    return "".join(" ".join(repr(v) for v in p) + "\n" for p in points)


def grid_control_points(points, per_axis):
    """A regular grid of control points over the bounding box of the points."""
    axes = []
    for values in zip(*points):
        lo, hi = min(values), max(values)
        if hi <= lo:
            raise PointError("The model is flat along one axis, so a grid of control points "
                             "over it is degenerate. Use the model points instead.")
        axes.append([lo + (hi - lo) * i / (per_axis - 1) for i in range(per_axis)])
    grid = [[]]
    for axis in axes:
        grid = [p + [v] for p in grid for v in axis]
    return grid
