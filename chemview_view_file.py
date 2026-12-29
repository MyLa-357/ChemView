"""Portable snapshots of a displayed structure, camera and volumetric data."""

from io import BytesIO
import json
import math
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile

import numpy as np
from PySide6.QtCore import QIODevice, QSaveFile
from PySide6.QtGui import QColor, QQuaternion

from chemview_bonds import BOND_STROKES
from chemview_geometry import atom_signature
from chemview_i18n import Message, display
from chemview_orbital_surface import OrbitalColors
from chemview_vibration import AMPLITUDE_OPTIONS


EXTENSION = ".cvview"
FILTER = Message("ChemView 视图 (*.cvview)", "ChemView View (*.cvview)")
MAX_GRID_BYTES = 128 * 1024 * 1024
MAX_HEADER_BYTES = 24 * 1024 * 1024
STYLES = ("ball", "stick", "wire")
VISIBILITY = ("show_element_labels", "show_atom_numbers", "show_axes", "show_cell",
              "show_atoms", "hide_hydrogens", "show_cp_labels")


def capture(view, source, step=None):
    frame = view.current()
    rotation, zoom, pan_x, pan_y = view.camera_pose()
    signature = atom_signature(frame["atoms"])
    fields = ("label", "atoms", "bonds", "probes", "source_indices", "energy", "cell", "atom_colors", "comparison",
              "crystal_sites", "space_group", "crystal_error", "contact_rules", "crystal_bounds")
    geometry = {key: frame[key] for key in fields if key in frame}
    geometry["label"] = display(geometry["label"])
    geometry["bond_orders"] = [[i, j, order] for (i, j), order in sorted(view.automatic_bond_orders().items())]
    settings = {
        "version": 1, "source": str(source), "source_step": step or view.idx + 1, "frame": geometry,
        "rotation": [rotation.scalar(), rotation.x(), rotation.y(), rotation.z()],
        "zoom": zoom, "pan": [pan_x, pan_y], "background": view.background.name(),
        "style": view.molecule_style, "atom_styles": list(view.atom_styles.items()),
        "selected": view.selected, "visibility": {k: getattr(view, k) for k in VISIBILITY},
        "shown_hydrogens": sorted(view.shown_hydrogens),
        "measurements": [indices for atoms, indices in view.measurements if atoms == signature],
        "vibration": [view.vib_mode, view.vib_phase] if view.has_vibration() else [[], 0.0], "surfaces": {},
    }
    if view.has_vibration():
        settings["vibration_display"] = [view.show_vib_paths, view.show_vib_atoms, view.vib_amplitude]
    overrides = view.current_bond_overrides()
    if overrides:
        settings["bond_overrides"] = [[i, j, order] for (i, j), order in sorted(overrides.items())]
    if view.charge_overlay and view.charge_overlay[0] == view.idx:
        settings["charges"] = view.charge_overlay[1:]
    if view.cavity_overlay and view.cavity_overlay[0] == view.idx:
        settings["cavity"] = view.cavity_overlay[1:]
    if view.aim_overlay and view.aim_overlay[0] is frame:
        _, points, active = view.aim_overlay
        settings["aim"] = [points, active["index"] if active else None, view.aim_paths]
    grids = {}
    if view.cube is not None and (view.cube_frame is None or view.cube_frame is frame):
        settings["isosurface"] = [view.cube_dataset, view.iso_value, view.iso_detail,
                                  view.iso_positive, view.iso_negative]
        grids["cube"] = view.cube
        if view.has_orbital_surface():
            settings["orbital_colors"] = view.orbital_colors.to_record()
        if view.esp_cube is not None:
            grids["esp"] = view.esp_cube
    from chemview_interact import appearance
    settings["appearance_v2"]=appearance(view)
    return settings, grids


def json_value(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"Cannot serialize {type(value).__name__}")


def write_view(path, view, source, step=None):
    settings, grids = capture(view, source, step)
    buffer = BytesIO()
    with ZipFile(buffer, "w", compression=ZIP_DEFLATED, compresslevel=3) as archive:
        for key, grid in grids.items():
            array = np.asarray(grid["data"], dtype="<f4")
            if array.nbytes > MAX_GRID_BYTES:
                raise ValueError(Message("网格过大，无法保存视图。", "The grid is too large for a view snapshot."))
            settings["surfaces"][key] = {k: v for k, v in grid.items() if k != "data"}
            settings["surfaces"][key]["datasets"] = array.shape[0]
            archive.writestr(f"{key}.f32", array.tobytes(order="C"))
        header = json.dumps(settings, ensure_ascii=False, allow_nan=False, default=json_value).encode("utf-8")
        if len(header) > MAX_HEADER_BYTES:
            raise ValueError(Message("结构或标注数据过大，无法保存视图。", "The structure or annotations are too large for a view snapshot."))
        archive.writestr("view.json", header)
    output = QSaveFile(str(path))
    if not output.open(QIODevice.OpenModeFlag.WriteOnly):
        raise OSError(output.errorString())
    contents = buffer.getvalue()
    if output.write(contents) != len(contents):
        output.cancelWriting()
        raise OSError(output.errorString())
    if not output.commit():
        raise OSError(output.errorString())


def require(condition):
    if not condition:
        raise ValueError(Message("视图文件中有无效或不受支持的数据。", "The view file contains invalid or unsupported data."))


def numbers(seq, length):
    return (isinstance(seq, (list, tuple)) and len(seq) == length
            and all(type(v) in (int, float) and math.isfinite(v) for v in seq))


def indices(seq, size):
    return isinstance(seq, list) and all(type(i) is int and 0 <= i < size for i in seq)


def valid_atoms(atoms):
    return isinstance(atoms, list) and all(
        numbers(atom, 4) and type(atom[0]) is int and 0 <= atom[0] <= 118 for atom in atoms)


def read_grid(archive, key, info):
    size = info.pop("datasets")
    shape = info["shape"]
    require(type(size) is int and 1 <= size <= 100000 and isinstance(shape, list) and len(shape) == 3
            and all(type(n) is int and n > 0 for n in shape))
    entry = archive.getinfo(f"{key}.f32")
    require(0 < entry.file_size == 4 * size * math.prod(shape) <= MAX_GRID_BYTES)
    data = np.frombuffer(archive.read(entry), dtype="<f4").reshape(size, *reversed(shape))
    require(np.isfinite(data).all() and valid_atoms(info["atoms"]))
    require(numbers(info["origin"], 3) and all(numbers(row, 3) for row in info["steps"])
            and len(info["steps"]) == 3 and abs(np.linalg.det(info["steps"])) >= 1e-14)
    ids = info["dataset_ids"]
    require(ids is None or (isinstance(ids, list) and len(ids) == size and all(type(i) is int for i in ids)))
    for name in ("name", "comment"):
        require(isinstance(info[name], str))
    if info.get("orbital"):
        require(isinstance(info["orbital"].get("label"), str))
    if info.get("field") in ("vasp", "XSF", "PGRID", "GGRID", "GRD"):
        require(numbers([info.get("initial_level")], 1) and info["initial_level"] > 0
                and info.get("unit") in ("raw", "ELF", "eV"))
    return dict(info, origin=np.array(info["origin"]), steps=np.array(info["steps"]), data=data)


def validate_settings(data, grids):
    frame = data["frame"]
    atoms = frame["atoms"]
    require(data["version"] == 1 and valid_atoms(atoms) and bool(atoms) and isinstance(frame["label"], str))
    n = len(atoms)
    require(all(indices(bond, n) and len(bond) == 2 for bond in frame.get("bonds", ())))
    if "probes" in frame:
        require(isinstance(frame["probes"],list) and all(numbers(x,3) for x in frame["probes"]))
    if "bond_orders" in frame:
        pairs = {tuple(sorted(pair)) for pair in frame.get("bonds", ())}
        require(isinstance(frame["bond_orders"], list))
        for bond in frame["bond_orders"]:
            require(isinstance(bond, list) and len(bond) == 3)
            i, j, order = bond
            require(indices([i, j], n) and (i, j) in pairs and type(order) in (int, str)
                    and order in BOND_STROKES and order != 0)
            pairs.remove((i, j))
    overrides = data.get("bond_overrides", [])
    require(isinstance(overrides, list))
    seen = set()
    for bond in overrides:
        require(isinstance(bond, list) and len(bond) == 3)
        i, j, order = bond
        require(indices([i, j], n) and i < j and type(order) in (int, str)
                and order in BOND_STROKES and (i, j) not in seen)
        seen.add((i, j))
    require(frame.get("energy") is None or numbers([frame["energy"]], 1))
    cell = frame.get("cell")
    require(cell is None or (len(cell) == 3 and all(numbers(row, 3) for row in cell)))
    if cell is not None:
        require(abs(np.linalg.det(cell)) > 1e-12)
    if "crystal_sites" in frame:
        sites = frame["crystal_sites"]
        require(cell is not None and isinstance(sites, list) and 0 < len(sites) <= 50000)
        require(all(numbers(s, 5) and type(s[0]) is int and 1 <= s[0] <= 118 and 0 <= s[4] <= 1 for s in sites))
    require(isinstance(frame.get("space_group", ""), str) and isinstance(frame.get("crystal_error", ""), str))
    if "crystal_bounds" in frame:
        bounds = frame["crystal_bounds"]
        require(isinstance(bounds, list) and len(bounds) == 3)
        require(all(numbers(pair, 2) and -1 <= pair[0] <= 0 and 1 <= pair[1] <= 2 for pair in bounds))
    if "contact_rules" in frame:
        rules = frame["contact_rules"]
        require(isinstance(rules, list) and len(rules) <= 64)
        require(all(numbers(row, 4) and all(type(z) is int and 0 <= z <= 118 for z in row[:2])
                    and 0 <= row[2] < row[3] <= 100 for row in rules))
    require(isinstance(data["source"], str) and type(data["source_step"]) is int and data["source_step"] >= 1)
    if frame.get("atom_colors"):
        require(len(frame["atom_colors"]) == n and all(QColor(color).isValid() for color in frame["atom_colors"]))
    if "comparison" in frame:
        require(numbers(frame["comparison"], 3))
    require(numbers(data["rotation"], 4) and .9 <= math.hypot(*data["rotation"]) <= 1.1)
    require(numbers(data["pan"], 2) and max(map(abs, data["pan"])) <= 100 and
            numbers([data["zoom"]], 1) and .25 <= data["zoom"] <= 6)
    require(QColor(data["background"]).isValid() and data["style"] in STYLES and indices(data["selected"], n))
    require(all(type(data["visibility"][k]) is bool for k in VISIBILITY))
    keep = data.get("shown_hydrogens", [])
    require(isinstance(keep, list) and indices(keep, n)
            and all(frame["atoms"][i][0] == 1 for i in keep))
    require(all(type(i) is int and 0 <= i < n and style in STYLES for i, style in data["atom_styles"]))
    require(all(indices(seq, n) and 2 <= len(set(seq)) == len(seq) <= 4 for seq in data["measurements"]))
    mode, phase = data["vibration"]
    require(numbers([phase], 1) and (not mode or len(mode) == n and all(numbers(row, 3) for row in mode)))
    if "vibration_display" in data:
        paths, highlight, amplitude = data["vibration_display"]
        require(type(paths) is bool and type(highlight) is bool and numbers([amplitude], 1)
                and amplitude in AMPLITUDE_OPTIONS)
    if "charges" in data:
        method, values, bound = data["charges"]
        require(isinstance(method, str) and numbers(values, n) and numbers([bound], 1) and bound >= 0)
    if "cavity" in data:
        name, spheres, vertices, faces = data["cavity"]
        require(isinstance(name, str) and all(numbers(row, 4) for row in spheres) and
                all(numbers(row, 3) for row in vertices) and
                all(indices(face, len(vertices)) and len(face) for face in faces))
    if "aim" in data:
        points, active, paths = data["aim"]
        require(all(type(p["index"]) is int and p["signature"] in (-3, -1, 1, 3)
                    and numbers(p["xyz"], 3) for p in points) and
                (active is None or any(p["index"] == active for p in points)) and
                all(all(numbers(xyz, 3) for xyz in path) for path in paths))
    if "cube" in grids:
        index, value, detail, positive, negative = data["isosurface"]
        require(type(index) is int and 0 <= index < grids["cube"]["data"].shape[0] and
                numbers([value], 1) and value > 0 and type(detail) is int and 4 <= detail <= 128 and
                type(positive) is bool and type(negative) is bool)
    require("esp" not in grids or "cube" in grids)
    if "orbital_colors" in data:
        require("cube" in grids and grids["cube"].get("field") == "orbital")
        OrbitalColors.from_record(data["orbital_colors"])


def read_view(path):
    try:
        with ZipFile(path, "r") as archive:
            entry = archive.getinfo("view.json")
            require(entry.file_size <= MAX_HEADER_BYTES)
            data = json.loads(archive.read(entry))
            grids = {key: read_grid(archive, key, info)
                     for key, info in data["surfaces"].items() if key in ("cube", "esp")}
        validate_settings(data, grids)
        data["frame"].setdefault("bond_orders", [])
        return data, grids
    except (BadZipFile, AttributeError, KeyError, TypeError, OverflowError, RuntimeError) as exc:
        raise ValueError(Message("无法读取 ChemView 视图文件。", "The ChemView view file could not be read.")) from exc


def restore_view(view, data, grids, *, surface=None):
    frame = view.current()
    if "appearance_v2" in data:
        from chemview_interact import apply_appearance
        apply_appearance(view,data["appearance_v2"])
    view.apply_camera((QQuaternion(*data["rotation"]), data["zoom"], *data["pan"]))
    view.set_background(data["background"])
    view.molecule_style = data["style"]
    view.atom_styles = dict(data["atom_styles"])
    if data.get("bond_overrides"):
        view.bond_overrides[view.idx] = {(i, j): order for i, j, order in data["bond_overrides"]}
    else:
        view.bond_overrides.pop(view.idx, None)
    view.selected = list(data["selected"])
    view.shown_hydrogens = set(data.get("shown_hydrogens", []))
    for key in VISIBILITY:
        setattr(view, key, data["visibility"][key])
    signature = atom_signature(frame["atoms"])
    view.measurements = [(signature, tuple(i)) for i in data["measurements"]]
    mode, phase = data["vibration"]
    if mode:
        view.show_vib_paths, view.show_vib_atoms, view.vib_amplitude = data.get("vibration_display", [False, False, 1.0])
    view.set_vibration(mode, phase=phase)
    if "charges" in data:
        view.charge_overlay = (view.idx, *data["charges"])
    if "cavity" in data:
        view.cavity_overlay = (view.idx, *data["cavity"])
    if "aim" in data:
        points, active, view.aim_paths = data["aim"]
        view.aim_overlay = (frame, points, next((p for p in points if p["index"] == active), None))
    if "cube" in grids:
        index, value, detail, positive, negative = data["isosurface"]
        view.iso_value, view.iso_detail, view.iso_positive, view.iso_negative = value, detail, positive, negative
        if "orbital_colors" in data:
            view.orbital_colors = OrbitalColors.from_record(data["orbital_colors"])
        view.set_cube(grids["cube"], dataset=index, esp=grids.get("esp"), surface=surface)
        view.cube_frame = frame
    view.update()
