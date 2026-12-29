"""Readers for opt-in result views. Every parsed log row retains its source line."""

import math
from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from chemview_i18n import (
    Message,
)

import re

from chemview_extras import BOHR_TO_ANG, NUM, to_float
from chemview_gaussian_input import gaussian_card_requirements, gaussian_route_tokens


NUMBER = re.compile(NUM)
POPULATION_HEADER = re.compile(
    r"^\s*(Mulliken|Loewdin|Lowdin|Löwdin|Hirshfeld|APT|ESP|CHELPG|Merz.Kollman|Coulson)"
    r"\s+(?:atomic\s+)?charges\b", re.I)
ATOM_ROW = re.compile(r"^\s*(\d+)\s+([A-Z][a-z]?)\s+(?::\s*)?(" + NUM + r")(?:\s|$)")
NPA_ROW = re.compile(r"^\s*([A-Z][a-z]?)\s+(\d+)\s+(" + NUM + r")(?:\s|$)")
SHIELDING_ROW = re.compile(
    r"^\s*(\d+)\s+([A-Z][a-z]?)\s+Isotropic\s*=\s*(" + NUM +
    r")\s+Anisotropy\s*=\s*(" + NUM + r")")
OPT_ROW = re.compile(
    r"^\s*((?:Maximum|RMS) (?:Force|Displacement))\s+(" + NUM + r")\s+("
    + NUM + r")\s+(YES|NO)\s*$", re.I)


def numeric_columns(text):
    """Parse numeric columns, including adjacent signed fixed-width values."""
    if NUMBER.sub("", text).strip():
        return []
    values = [to_float(value) for value in NUMBER.findall(text)]
    return values if all(math.isfinite(value) for value in values) else []


def numeric_output(text):
    """Find a rectangular leading numeric data block in a plain-text export."""
    rows = []
    for line in text.splitlines():
        content = line.split("#", 1)[0].strip()
        if not content:
            continue
        values = numeric_columns(content.replace(",", " "))
        if len(values) < 2 or (rows and len(rows[0]) != len(values)):
            if rows:
                break
            continue
        rows.append(values)
    return rows



def table_lines(lines, start, match, *, lead=8):
    """Yield a contiguous table after a short heading or separator."""
    found = False
    for i in range(start, len(lines)):
        row = match(lines[i])
        if row is not None:
            found = True
            yield i + 1, row
        elif found or i >= start + lead:
            break


def charges(lines):
    blocks = []
    for i, text in enumerate(lines):
        npa = "summary of natural population analysis" in text.lower()
        header = POPULATION_HEADER.match(text)
        if not npa and not header:
            continue
        name = "NPA" if npa else header[1]
        if "hydrogens summed" in text.lower():
            name += Message("（氢并入重原子）")
        pattern = NPA_ROW if npa else ATOM_ROW
        rows, cm5_rows = [], []
        for source, match in table_lines(lines, i + 1, pattern.match):
            atom, symbol, value = (match[2], match[1], match[3]) if npa else match.groups()
            rows.append((int(atom), symbol, to_float(value), source))
            if name.lower() == "hirshfeld" and "cm5" in text.lower():
                rest = numeric_columns(lines[source - 1][match.end():])
                if len(rest) == 5:
                    cm5_rows.append((int(atom), symbol, rest[-1], source))
        if rows:
            # ORCA numbers atomic charge rows from zero.
            if rows[0][0] == 0:
                rows = [(index + 1, symbol, charge, line) for index, symbol, charge, line in rows]
            blocks.append((name, i + 1, rows))
        if cm5_rows and len(cm5_rows) == len(rows):
            blocks.append(("CM5", i + 1, cm5_rows))
    return blocks


def charge_file(text):
    """Read the Multiwfn .chg format (element, coordinates in Å, charge in e)."""
    rows = []
    for line, text_row in enumerate(text.splitlines(), 1):
        fields = text_row.split()
        if not fields:
            continue
        if (len(fields) != 5 or not re.fullmatch(r"[A-Za-z]{1,2}", fields[0])
                or any(NUMBER.fullmatch(value) is None for value in fields[1:])):
            raise ValueError(Message(".chg 第 %d 行应为元素符号、X、Y、Z 和电荷。",
                                     "Line %d of the .chg file must contain an element, X, Y, Z, and charge.") % line)
        values = tuple(map(to_float, fields[1:]))
        if not all(map(math.isfinite, values)):
            raise ValueError(Message(".chg 第 %d 行含有非有限数值。", "Non-finite value on .chg line %d.") % line)
        rows.append((len(rows) + 1, fields[0].capitalize(), *values, line))
    return rows


CP_HEADER = re.compile(r"^\s*-*\s*CP\s+(\d+)\s*,?\s*Type\s*(\(\s*3\s*,\s*[+-]?[13]\s*\))", re.I)
CP_POSITION = re.compile(r"^\s*(?:Position\s*\((Angstrom|Å|Bohr)\)|CP Position)\s*:\s*(.*)$", re.I)
CP_PROPERTIES = (
    ("rho", r"Density of all electrons"),
    ("laplacian", r"Laplacian of electron density"),
    ("kinetic", r"Lagrangian kinetic energy G\(r\)"),
    ("potential", r"Potential energy density V\(r\)"),
    ("energy", r"Energy density(?: E\(r\) or H\(r\))?"),
    ("ellipticity", r"Ellipticity(?: of electron density| of bcp)?(?: \(.*?\))?"),
    ("esp", r"Total ESP"),
)
CP_NUMBER = re.compile(r"^\s*(" + "|".join(pattern for _, pattern in CP_PROPERTIES)
                       + r")\s*:\s*(" + NUM + r")(?:\s|$)", re.I)


def aim_critical_points(text):
    """Read Multiwfn CPprop sections, keeping source lines and atomic units."""
    points = []
    point = None
    for line, text_row in enumerate(text.splitlines(), 1):
        header = CP_HEADER.match(text_row)
        if header:
            signature = int(header[2].strip("()").split(",")[1])
            point = {"index": int(header[1]), "signature": signature, "line": line}
            points.append(point)
        elif point is not None:
            position = CP_POSITION.match(text_row)
            if position:
                coordinates = numeric_columns(position[2])
                if len(coordinates) == 3:
                    angstrom = (position[1] or "").lower() in ("angstrom", "å")
                    if angstrom or "xyz" not in point:
                        factor = 1.0 if angstrom else BOHR_TO_ANG
                        point["xyz"] = tuple(coord * factor for coord in coordinates)
                continue
            value = CP_NUMBER.match(text_row)
            if value and math.isfinite(number := to_float(value[2])):
                key = next(key for key, pattern in CP_PROPERTIES if re.fullmatch(pattern, value[1], re.I))
                point[key] = number
    return [point for point in points if "xyz" in point]



def nmr(lines):
    """Return separate shielding calculations in ppm."""
    blocks = []
    for i, text in enumerate(lines):
        if "magnetic shielding" not in text.lower() or "(ppm)" not in text:
            continue
        rows = []
        for j in range(i + 1, len(lines)):
            line = lines[j]
            match = SHIELDING_ROW.match(line)
            if match:
                rows.append((int(match[1]), match[2], to_float(match[3]), to_float(match[4]), j + 1))
                continue
            stripped = line.strip()
            if not stripped or re.match(r"(?:[XYZ]{2}\s*=|Eigenvalues:)", stripped):
                if not rows and j > i + 5:
                    break
                continue
            break
        if rows:
            blocks.append((text.strip().rstrip(":"), i + 1, rows))
    return blocks


def optical_rotation(lines):
    pattern = re.compile(
        r"\[Alpha\](?:\s*\(\s*(" + NUM + r")\s*(nm|A|Å)\s*\)|(D))"
        r"\s*=\s*(" + NUM + r")\s*(?:deg\.?|degrees?)", re.I)
    rows = []
    for i, line in enumerate(lines, 1):
        for match in pattern.finditer(line):
            wavelength = to_float(match[1]) / (10 if match[2].lower() != "nm" else 1) if match[1] else None
            rows.append((wavelength, to_float(match[4]), Message("D 线（静态）") if match[3] else Message("频率相关"), i))
    return rows


def irc_tables(lines):
    tables = []
    row = re.compile(r"^\s*(\d+)\s+(" + NUM + r")\s+(" + NUM + r")\s*$")
    energy_reference = re.compile(r"Energies reported relative to the TS energy of\s+(" + NUM + r")", re.I)
    for i, text in enumerate(lines):
        if "summary of reaction path following" not in text.lower():
            continue
        refs = [energy_reference.search(line) for line in lines[max(0, i - 8):i]]
        reference = next((to_float(m[1]) for m in reversed(refs) if m), None)
        points = [(int(m[1]), to_float(m[3]), to_float(m[2]), j)
                  for j, m in table_lines(lines, i + 1, row.fullmatch)]
        if points:
            tables.append((i + 1, reference, points))
    return tables


IRC_ACCEPTED_POINT = re.compile(r"Point Number:\s*(\d+)\s+Path Number:\s*(\d+)", re.I)
IRC_DIRECTION = re.compile(r"Point Number\s+(\d+)\s+in\s+(FORWARD|REVERSE)\s+path direction", re.I)
IRC_COORDINATE = re.compile(r"NET REACTION COORDINATE UP TO THIS POINT\s*=\s*(" + NUM + r")", re.I)
GAUSSIAN_ROUTE_START = re.compile(
    r"^\s*#(?:[pnt](?=\s|$)|(?=\s*(?:[a-z][\w+()-]*[/=]|(?:AM1|PM3|PM6|PM7|PDDG|IRC)\b)))", re.I)
GAUSSIAN_CHARGE = re.compile(r"^\s*Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", re.I)
GAUSSIAN_MEMORY = re.compile(r"[1-9]\d*(?:[KMGT][BW]?)?", re.I)
JOB_BOUNDARIES = ("Normal termination of Gaussian", "Error termination", "--Link1--")


@dataclass(frozen=True)
class GaussianIrcJob:
    start: int
    end: int
    route: str
    charge_spin: tuple | None
    memory: str
    processors: str
    checkpoint: str


def irc_geometry_map(lines, frames, start, end, rows):
    """Match summary coordinates to accepted IRC points and their printed geometries."""
    frame_lines = [frame["line"] for frame in frames]
    pending = None
    previous = start
    candidates = {}
    directions = {}
    for index in range(start, end):
        text = lines[index]
        if match := IRC_DIRECTION.search(text):
            pending = int(match[1]), match[2].upper()
        match = IRC_ACCEPTED_POINT.search(text)
        if not match:
            continue
        number, path = map(int, match.groups())
        frame_index = bisect_right(frame_lines, index + 1) - 1
        if pending and pending[0] == number:
            directions.setdefault(path, set()).add(pending[1])
        if frame_index >= 0 and frame_lines[frame_index] > previous:
            coordinate = 0.0 if number == 0 else None
            # Some Gaussian versions print the entire CURRENT STRUCTURE before NET.
            limit=min(end,index+len(frames[frame_index]["atoms"])+40)
            for line in lines[index+1:limit]:
                if IRC_ACCEPTED_POINT.search(line) or IRC_DIRECTION.search(line):
                    break
                if net := IRC_COORDINATE.search(line):
                    coordinate = to_float(net[1])
                    break
            if coordinate is not None and math.isfinite(coordinate):
                candidates[path, number] = coordinate, frame_index
        previous, pending = index + 1, None

    matches = []
    for _, coordinate, _, _ in rows:
        indices = set()
        for (path, number), (net, frame_index) in candidates.items():
            if (coordinate == 0) != (number == 0) or abs(abs(net) - abs(coordinate)) > 0.000025:
                continue
            direction = directions.get(path)
            if coordinate != 0 and ((direction == {"FORWARD"} and coordinate < 0)
                                   or (direction == {"REVERSE"} and coordinate > 0)
                                   or (net < 0 and coordinate > 0)):
                continue
            indices.add(frame_index)
        matches.append(next(iter(indices)) if len(indices) == 1 else None)
    return matches


def gaussian_irc_job(lines, summary_line):
    """Read the route and total charge/spin from the Gaussian job owning a summary."""
    route_start = None
    start = 0
    for index, text in enumerate(lines[:summary_line - 1]):
        if text.lstrip().startswith(JOB_BOUNDARIES):
            start, route_start = index + 1, None
        elif GAUSSIAN_ROUTE_START.match(text):
            route_start = index
    memory = processors = checkpoint = ""
    if route_start is not None:
        for text in lines[start:route_start]:
            if value := re.fullmatch(r"\s*%mem\s*=\s*(\S+)\s*", text, re.I):
                if GAUSSIAN_MEMORY.fullmatch(value[1]):
                    memory = value[1]
            elif value := re.fullmatch(r"\s*%nproc(?:shared)?\s*=\s*([1-9]\d*)\s*", text, re.I):
                processors = value[1]
            elif value := re.fullmatch(r"\s*Will use up to\s+([1-9]\d*)\s+processors? via shared memory\.\s*", text, re.I):
                if not processors:
                    processors = value[1]
            elif value := re.fullmatch(r"\s*%chk\s*=\s*(.+?)\s*", text, re.I):
                checkpoint = value[1].strip('"')
        start = route_start
        parts = []
        for text in lines[route_start:summary_line - 1]:
            if not text.strip() or re.fullmatch(r"\s*-{6,}\s*", text):
                break
            parts.append(text[1:] if text.startswith(" ") else text)
        # Gaussian 09 wraps its echoed route into 70-character pieces.
        route = "".join(part if len(part) == 70 else part + " " for part in parts).strip()
    else:
        route = ""
    charge = next((match for text in lines[start:summary_line - 1]
                   if (match := GAUSSIAN_CHARGE.match(text)) and "fragment" not in text.lower()), None)
    spin = (int(charge[1]), int(charge[2])) if charge else None
    return GaussianIrcJob(start, summary_line - 1, route, spin, memory, processors, checkpoint)


def gaussian_job_at_frame(lines, line):
    end = next((index for index in range(line, len(lines))
                if lines[index].lstrip().startswith(JOB_BOUNDARIES) or GAUSSIAN_ROUTE_START.match(lines[index])),
               len(lines))
    return gaussian_irc_job(lines, end + 1)


def geometry_by_log_ranges(lines, frames, spans):
    """Map source ranges to a geometry only if all lines belong to the same frame and job."""
    printed = sorted((frame["line"], i) for i, frame in enumerate(frames) if frame.get("line"))
    boundaries = [i for i, line in enumerate(lines, 1)
                  if line.lstrip().startswith(JOB_BOUNDARIES) or GAUSSIAN_ROUTE_START.match(line)]
    mapped = []
    for start, end in spans:
        index = bisect_right(printed, (start, len(frames))) - 1
        last = bisect_right(printed, (end, len(frames))) - 1
        job = bisect_right(boundaries, end)
        if index >= 0 and index == last and (job == 0 or boundaries[job - 1] < printed[index][0]):
            mapped.append(printed[index][1])
        else:
            mapped.append(None)
    return mapped


def matching_energy_frames(lines, frames, start, end, energies, *, optimized=False):
    """Match summary energies to unique, job-local geometries with independently printed energies."""
    scoped = [(i, frame) for i, frame in enumerate(frames)
              if start <= (frame.get("line") or 0) < end
              and frame["line"] <= (frame.get("scfLine") or 0) < end
              and frame.get("energy") is not None]
    if optimized:
        accepted_lines = [index + 1 for index in range(start - 1, end - 1)
                          if "optimization completed" in lines[index].lower()
                          or "stationary point found" in lines[index].lower()]
        if accepted_lines:
            accepted = set(geometry_by_log_ranges(lines, frames, [(line, line) for line in accepted_lines]))
            scoped = [(i, frame) for i, frame in scoped if i in accepted]
    mapped = []
    for energy in energies:
        candidates = [i for i, frame in scoped if abs(frame["energy"] - energy) <= 5.5e-6]
        mapped.append(candidates[0] if len(candidates) == 1 else None)
    counts = Counter(mapped)
    return [index if counts[index] == 1 else None for index in mapped]


def gaussian_verification_route(route):
    """Drop the original job type and checkpoint inputs while retaining reusable settings."""
    tokens = gaussian_route_tokens(route)
    gen = any(re.search(r"(?:^|/)gen(?:ecp)?(?:$|/)", token, re.I) for token in tokens)
    settings = []
    for token in tokens:
        lowered = token.lower()
        key = re.split(r"[=(]", lowered, 1)[0]
        if key in {"irc", "ircmax", "opt", "freq", "sp", "force", "scan", "units", "chkbasis"}:
            continue
        if gen and key in {"5d", "7f"}:
            continue
        if key in {"geom", "geometry"}:
            if re.search(r"\bconnectivity\b", lowered):
                settings.append("Geom=Connectivity")
            continue
        if key == "guess" and re.search(r"\b(?:read|only|cards|alter|tcheck|check)\b", lowered):
            continue
        settings.append(token)
    return " ".join(settings)


def gaussian_original_cards(text, job, symbols):
    """Find a unique original input section compatible with the log and atom order."""
    matches = set()
    route = [token.lower() for token in gaussian_route_tokens(gaussian_verification_route(job.route))]
    for section in re.split(r"(?im)^\s*--Link1--\s*$", text):
        source = section.splitlines()
        start = next((i for i, line in enumerate(source) if line.lstrip().startswith("#")), None)
        if start is None:
            continue
        groups = re.split(r"\n[ \t]*\n(?:[ \t]*\n)*", "\n".join(source[start:]).strip(), maxsplit=3)
        if len(groups) < 3:
            continue
        original_route = gaussian_verification_route(" ".join(groups[0].splitlines()))
        if sorted(token.lower() for token in gaussian_route_tokens(original_route)) != sorted(route):
            continue
        geometry = groups[2].splitlines()
        spin = re.fullmatch(r"\s*(-?\d+)[ ,]+([1-9]\d*)\s*", geometry[0])
        if not spin or (job.charge_spin and tuple(map(int, spin.groups())) != job.charge_spin):
            continue
        labels = [line.split()[0].rstrip(",").lower() for line in geometry[1:] if line.split()]
        if len(labels) == len(symbols) and all(label in (str(z), symbol.lower())
                                              for label, (z, symbol) in zip(labels, symbols)):
            matches.add("\n\n".join(groups[3:]))
    return next(iter(matches)) if len(matches) == 1 else None


def gaussian_log_basis(lines, atom_count):
    for start, line in enumerate(lines):
        if not ("general basis read from cards:" in line.lower()
                or "basis set in the form of general basis input" in line.lower()):
            continue
        centers, seen, cards, body = [], set(), [], []
        for text in lines[start + 1:]:
            value = text.strip()
            if match := re.fullmatch(r"Centers:\s+(\d+(?:\s+\d+)*)", value, re.I):
                centers.extend(map(int, match[1].split()))
            elif not centers and (match := re.fullmatch(r"(\d+(?:\s+[1-9]\d*)*)\s+0", value)):
                centers = list(map(int, match[1].split()))
            elif centers and value == "****" and valid_basis_block(body):
                if seen.intersection(centers) or len(set(centers)) != len(centers):
                    break
                seen.update(centers)
                for offset in range(0, len(centers), 18):
                    cards.extend((" ".join(map(str, sorted(centers)[offset:offset + 18])) + " 0",
                                  *body, "****"))
                if seen == set(range(1, atom_count + 1)):
                    return "\n".join(cards)
                centers, body = [], []
            elif centers and value and value != "****":
                body.append(value)
            else:
                break
    return ""


def valid_basis_block(body):
    if len(body) == 1:
        return bool(re.fullmatch(r"[a-zA-Z\d][\w+*,-]*(?:\([\w+,* -]+\))?", body[0]))
    index = 0
    while index < len(body):
        shell = re.fullmatch(r"([SPDFGHIKLM]+)\s+([1-9]\d*)\s+(" + NUM + ")", body[index], re.I)
        if not shell:
            return False
        end = index + 1 + int(shell[2])
        if end > len(body) or not all(len(numeric_columns(line)) == len(shell[1]) + 1
                                      for line in body[index + 1:end]):
            return False
        index = end
    return index != 0


def gaussian_log_ecp(lines, atoms):
    """Reconstruct scalar ECP cards from a complete Gaussian parameter table."""
    for start, line in enumerate(lines):
        if "Pseudopotential Parameters" not in line:
            continue
        centers = []
        for text in lines[start + 1:]:
            value = text.strip()
            if match := re.fullmatch(r"(\d+)\s+(\d+)(?:\s+(\d+))?", value):
                centers.append((int(match[1]), int(match[2]), int(match[3]) if match[3] else None, []))
            elif centers and value.startswith("===="):
                break
            elif centers:
                centers[-1][3].append(value)
        if [(number, z) for number, z, _, _ in centers] != [
                (i, atom[0]) for i, atom in enumerate(atoms, 1)]:
            continue
        cards = []
        for number, z, valence, rows in centers:
            if valence is None and rows == ["No pseudopotential on this center."]:
                continue
            components = gaussian_ecp_components(rows)
            if valence is None or not 0 < valence < z or not components:
                break
            cards.extend((f"{number} 0", f"CV{number:06d} {len(components) - 1} {z - valence}"))
            for title, terms in components:
                cards.extend((title, str(len(terms)), *terms))
        else:
            return "\n".join(cards)
    return ""


def gaussian_ecp_components(rows):
    if not rows or not (head := re.fullmatch(r"([SPDFGHIKLM]) and up", rows[0])):
        return []
    momentum = "SPDFGHIKLM"
    titles = [rows[0], *(f"{symbol} - {head[1]}" for symbol in momentum[:momentum.index(head[1])])]
    components = []
    for row in rows:
        if row in titles:
            index = len(components)
            if index >= len(titles) or row != titles[index]:
                return []
            components.append((row, []))
        elif match := re.fullmatch(r"(\d+)\s+(" + NUM + r")\s+(" + NUM + r")\s+(" + NUM + r")", row):
            if not components or to_float(match[4]) != 0:
                return []
            components[-1][1].append(" ".join(match.groups()[:3]))
        else:
            return []
    return components if len(components) == len(titles) and all(terms for _, terms in components) else []


def gaussian_cards_from_log(lines, job, atoms):
    basis_required, ecp_required, other_required = gaussian_card_requirements(
        gaussian_verification_route(job.route))
    section = lines[job.start:job.end]
    basis = gaussian_log_basis(section, len(atoms)) if basis_required else ""
    ecp = gaussian_log_ecp(section, atoms) if ecp_required else ""
    complete = (not basis_required or bool(basis)) and (not ecp_required or bool(ecp)) and not other_required
    return "\n\n".join(part for part in (basis, ecp) if part), complete


def rigid_scan(lines, start):
    """Read the row-oriented rigid scan summary."""
    if start >= len(lines):
        return []
    columns = lines[start].split()
    if len(columns) < 3 or columns[0] != "N" or columns[-1] != "SCF":
        return []

    def match(line):
        parts = line.split(maxsplit=1)
        if len(parts) != 2 or not parts[0].isdigit():
            return None
        values = numeric_columns(parts[1])
        if len(values) == len(columns) - 1:
            return int(parts[0]), values
        return None

    return [(number, values[-1], dict(zip(columns[1:-1], values[:-1])), line)
            for line, (number, values) in table_lines(lines, start + 1, match)]


def optimized_scan(lines, start, offset):
    """Read transposed blocks of points. Gaussian 16 may print an energy offset."""
    points = []
    i = start
    while i + 1 < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        ids = lines[i].split()
        next_line = lines[i + 1].strip()
        if not all(token.isdigit() for token in ids) or not next_line.lower().startswith("eigenvalues --"):
            break
        energies = numeric_columns(next_line.split("--", 1)[1])
        if len(energies) != len(ids):
            break
        coordinates = [{} for _ in ids]
        energy_line = i + 2
        i += 2
        while i < len(lines):
            parts = lines[i].split(maxsplit=1)
            if len(parts) != 2 or not re.fullmatch(r"[A-Za-z][\w-]*", parts[0]):
                break
            values = numeric_columns(parts[1])
            if len(values) != len(ids):
                break
            for cell, value in zip(coordinates, values):
                cell[parts[0]] = value
            i += 1
        points.extend((int(n), e + offset, cs, energy_line)
                      for n, e, cs in zip(ids, energies, coordinates))
    return points


def scan_tables(lines):
    tables = []
    offset_pattern = re.compile(r"add\s+(" + NUM + r")\s+to energies", re.I)
    variable = re.compile(r"^\s*!\s+(\w+)\s+([RADBL]\([^)]*\))\s+" + NUM + r"\s+Scan\b", re.I)
    selected = {}
    for i, text in enumerate(lines):
        entry = variable.match(text)
        if entry:
            selected[entry[1]] = entry[2]
        lower = text.lower()
        if "summary of optimized potential surface scan" in lower:
            match = offset_pattern.search(text)
            offset = to_float(match[1]) if match else 0
            points = optimized_scan(lines, i + 1, offset)
            title = Message("柔性扫描")
        elif "summary of the potential surface scan:" in lower:
            points = rigid_scan(lines, i + 1)
            title = Message("刚性扫描")
        else:
            continue
        if points:
            tables.append((title, i + 1, points, selected.copy()))
        selected.clear()
    return tables


def optimization(lines):
    rows, step = [], 0
    for i, text in enumerate(lines, 1):
        match = OPT_ROW.fullmatch(text)
        if match is None:
            continue
        if match[1].lower() == "maximum force":
            step += 1
        if step:
            rows.append((step, match[1], to_float(match[2]), to_float(match[3]), match[4], i))
    return rows


def trajectory(lines):
    """Read direct trajectory energy tables with an explicit time unit."""
    tables = []
    for i, text in enumerate(lines):
        if not re.search(r"\bTime\s*\(fs\)", text, re.I):
            continue
        columns = list(re.finditer(r"([^()]+?)\s*\(([^()]+)\)", text))
        labels = [m[1].strip() + " / " + m[2].strip() for m in columns]
        if len(labels) < 2 or not any(re.search(r"kinetic|potent|energy|delta e", label, re.I)
                                      for label in labels[1:]):
            continue

        def match(line):
            values = numeric_columns(line)
            if len(values) == len(labels):
                return values
            return None

        rows = [(*values, j) for j, values in table_lines(lines, i + 1, match)]
        if rows:
            tables.append((i + 1, labels, rows))
    return tables


def indexed_matrix(lines, start):
    """Read a Gaussian matrix printed in sequential blocks of columns."""
    columns, cells = [], {}
    for i in range(start, len(lines)):
        text = lines[i].strip()
        if not text or set(text) == {"-"}:
            continue
        text = re.sub(r"^(\d+)\.\s+[A-Z][a-z]?\s+", r"\1 ", text)
        parts = text.split()
        if parts[0].lower() == "atom":
            parts = parts[1:]
            if not parts:
                continue
        if all(token.isdigit() for token in parts):
            columns = [int(token) for token in parts]
            continue
        values = numeric_columns(text.split(maxsplit=1)[1]) if len(parts) > 1 else []
        if columns and parts[0].isdigit() and len(values) == len(columns):
            index = int(parts[0])
            cells.update(((index, col), value) for col, value in zip(columns, values))
        elif cells or i - start > 12:
            break
    return cells


def duschinsky_matrices(lines):
    matrices = []
    for i, line in enumerate(lines):
        if re.match(r"\s*(?:Final\s+)?Duschinsky matrix\s*[:.]?\s*$", line, re.I):
            matrix = indexed_matrix(lines, i + 1)
            if matrix:
                matrices.append((i + 1, matrix))
    return matrices


def wiberg_matrices(lines):
    matrices = []
    for i, line in enumerate(lines):
        if "wiberg bond index matrix in the nao basis" in line.lower():
            matrix = indexed_matrix(lines, i + 1)
            if matrix:
                matrices.append((i + 1, matrix))
    return matrices


def fchk_records(text, keys):
    wanted = set(keys)
    header = re.compile(r"^(.+?)\s{2,}([IR])\s+(?:N=\s*(\d+)\s*|(" + NUM + r")\s*)$")
    lines = text.splitlines()
    records = {}
    for i, raw in enumerate(lines):
        match = header.fullmatch(raw)
        if not match or match[1].strip() not in wanted:
            continue
        name, kind, count, scalar = match.groups()
        convert = int if kind == "I" else to_float
        if count is None:
            records[name.strip()] = (convert(scalar), i + 1)
            continue
        n = int(count)
        values = []
        for j in range(i + 1, len(lines)):
            try:
                values.extend(convert(token) for token in lines[j].split())
            except ValueError:
                break
            if len(values) >= n:
                break
        if len(values) == n:
            records[name.strip()] = (values, i + 1)
    return records


def vibronic_transitions(lines):
    """Read tables with explicit energy/intensity or frequency/intensity headers."""
    rows = []
    for i, line in enumerate(lines):
        if not re.search(r"\b(?:reported\s+(?:vibronic\s+)?transitions|vibronic\s+transitions)\b", line, re.I):
            continue
        for j in range(i + 1, min(len(lines), i + 10)):
            header = lines[j]
            if (re.search(r"\b(?:frequency|energy)\b", header, re.I)
                    and re.search(r"\bintensity\b", header, re.I)
                    and re.search(r"cm\s*\^?\s*-1|cm⁻¹", header, re.I)):
                def match(text):
                    values = numeric_columns(text)
                    return values if len(values) == 2 else None
                rows.extend((x, y, source) for source, (x, y) in table_lines(lines, j + 1, match))
                break
    return rows


def spectrum_file(text):
    rows = []
    for i, line in enumerate(text.splitlines(), 1):
        if not line.strip() or line.lstrip().startswith(("#", "!", ";")):
            continue
        parts = line.strip().replace(",", " ").split()
        values = numeric_columns(" ".join(parts[:2]))
        if len(values) == 2:
            rows.append((*values, i))
    return rows


def pcm_metadata(lines):
    pattern = re.compile(
        r"Polarizable Continuum Model|\b(?:IEFPCM|CPCM|SMD)\b|Solvent\s*:"
        r"|Tesserae|GePol|(?:Total|Cavity) surface area|Cavity volume|PrintSpheres", re.I)
    return [(line.strip(), i) for i, line in enumerate(lines, 1) if pattern.search(line)]


def cavity_spheres(text, unit):
    """Read an explicit x, y, z, radius table, in the unit selected at import."""
    scale = BOHR_TO_ANG if unit == "bohr" else 1.0
    rows = []
    for i, line in enumerate(text.splitlines(), 1):
        body = line.partition("#")[0].replace(",", " ").split()
        if not body or body[0].lower() == "x":
            continue
        values = numeric_columns(" ".join(body))
        if len(values) != 4 or values[-1] <= 0:
            raise ValueError(Message("第 %d 行需要四列 x、y、z、正半径。") % i)
        rows.append((*[value * scale for value in values], i))
    return rows


def cavity_off(text, unit):
    """Read Gaussian GeomView points.off as vertices and optional faces."""
    lines = [line.partition("#")[0].split() for line in text.splitlines()]
    lines = [line for line in lines if line]
    if not lines or lines[0][0] != "OFF":
        raise ValueError(Message("未找到 OFF 文件头。"))
    if len(lines[0]) > 1:
        lines[0] = lines[0][1:]
    else:
        lines = lines[1:]
    if not lines or len(lines[0]) < 3:
        raise ValueError(Message("OFF 缺少网格尺寸。"))
    count, face_count, _ = map(int, lines[0][:3])
    if count < 1 or face_count < 0 or len(lines) < 1 + count + face_count:
        raise ValueError(Message("OFF 网格不完整。"))
    scale = BOHR_TO_ANG if unit == "bohr" else 1.0
    vertices = []
    for row in lines[1:1 + count]:
        coords = numeric_columns(" ".join(row[:3]))
        if len(coords) != 3:
            raise ValueError(Message("OFF 顶点坐标不完整。"))
        vertices.append(tuple(value * scale for value in coords))
    faces = []
    for row in lines[1 + count:1 + count + face_count]:
        n = int(row[0])
        face = tuple(map(int, row[1:n + 1]))
        if n < 1 or len(face) != n or any(not 0 <= i < count for i in face):
            raise ValueError(Message("OFF 面的索引不合法。"))
        faces.append(face)
    return vertices, faces


def ampac_summary(lines):
    pattern = re.compile(
        r"^\s*(?:FINAL HEAT OF FORMATION|HEAT OF FORMATION|TOTAL ENERGY|ELECTRONIC ENERGY"
        r"|CORE.CORE REPULSION|IONIZATION POTENTIAL|DIPOLE(?: MOMENT)?"
        r"|GRADIENT NORM|MOLECULAR WEIGHT)\s*[:=]", re.I)
    return [(line.strip(), i) for i, line in enumerate(lines, 1) if pattern.search(line)]
