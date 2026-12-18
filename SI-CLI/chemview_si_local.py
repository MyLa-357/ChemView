"""Deterministic extraction of Cartesian coordinate tables from SI text."""

from statistics import median
import re

from chemview_si_validation import SOURCE_ATOM, Z


PAGINATION = re.compile(r"(?:S\d+|page\s+\d+(?:\s+of\s+\d+)?)", re.I)
CONTINUATION = re.compile(r".*\b(?:coordinates|table)\b.*\bcont(?:inued|\.)\b.*", re.I)
COMMENT = re.compile(r"(?:figure|fig\.|table\s+s?\d+|cartesian coordinates|coordinates|"
                     r"optimized geometries|computational details|symbol\b|atom\b|x\s+y\s+z\b)", re.I)
UNITS = re.compile(r"(?:coordinate(?:s)?(?:\s+(?:are\s+)?in)?\s*[:=(]?\s*|units?\s*[:=(]\s*)"
                   r"(angstroms?|Å|bohr|a\.u\.)", re.I)
POSITIONS = ("x", "y", "z")


def coordinate_groups(line):
    matches = list(SOURCE_ATOM.finditer(line))
    if not matches:
        return []
    end = 0
    for match in matches:
        prefix = line[end:match.start()].strip()
        if match[1] not in Z or (prefix and not prefix.isdecimal()):
            return []
        end = match.end()
    if line[end:].strip():
        return []
    return [(match.start(), {"element": match[1], **dict(zip(POSITIONS, match.groups()[1:]))})
            for match in matches]


def record_from_table(rows, context, notes):
    text = "\n".join(context)
    count = re.fullmatch(r"\d+", context[-2].strip()) if len(context) >= 2 else None
    if count and 0 < int(count[0]) != sum(len(row[2]) for row in rows):
        notes = [*notes, f"The adjacent XYZ header declares {count[0]} atoms. Check table completeness."]
    width = max(len(row[2]) for row in rows)
    if width == 1:
        atoms = [items[0][1] for _, _, items in rows]
    else:
        anchors = [median(items[i][0] for _, _, items in rows if len(items) == width) for i in range(width)]
        columns = [[] for _ in range(width)]
        for _, _, items in rows:
            for index, (offset, atom) in enumerate(items):
                column = index if len(items) == width else min(range(width), key=lambda i: abs(anchors[i] - offset))
                columns[column].append(atom)
        atoms = [atom for column in columns for atom in column]
    header = None
    for line in reversed(context):
        if re.match(r"^(?:S?[\d.]+\s+)?(?:Cartesian coordinates|optimized geometries)\b", line, re.I):
            break
        if (len(line) <= 105 and not line.isdecimal() and not COMMENT.match(line)
                and not re.search(r"\b(?:charge|multiplicity|formula|units?)\b", line, re.I)):
            header = line
            break

    def field(pattern):
        match = re.search(pattern, text, re.I | re.M)
        return match[1].strip() if match else None

    charge = field(r"\bcharge\s*[:=]\s*([+-]?\d+)\b")
    multiplicity = field(r"\b(?:spin\s+)?multiplicity\s*[:=]\s*(\d+)\b")
    unit = UNITS.search(text)
    pages = list(dict.fromkeys(page for page, _, _ in rows))
    return {
        "label": header,
        "formula": field(r"^\s*(?:molecular\s+)?formula\s*[:=]\s*([A-Z0-9₀-₉]+)\s*$"),
        "smiles": None,
        "charge": int(charge) if charge is not None else None,
        "multiplicity": int(multiplicity) if multiplicity is not None else None,
        "method": None, "software": None, "solvent": None, "is_transition_state": None,
        "coordinates": {"unit": unit[1] if unit else None, "atoms": atoms},
        "source_page": pages[0], "source_pages": pages,
        "raw_snippet": "\n".join([*context, *(line.strip() for _, line, _ in rows[:2])])[:300],
    }, notes


def local_tables(pages, *, total_pages):
    """Group adjacent table rows, ignoring page footers but respecting headings."""
    rows, context, notes = [], [], []
    previous = None

    def finish(issue=None):
        nonlocal rows, context, notes
        result = None
        if rows:
            result = record_from_table(rows, context, [*notes, issue] if issue else notes)
            rows, context, notes = [], [], []
        return result

    for page, text in pages:
        if previous is not None and page != previous + 1:
            if result := finish("Selected PDF pages are discontinuous at this table. Include its continuation pages."):
                yield result
            context = []
        saw_heading = bool(rows)
        for line in text.splitlines():
            stripped = line.strip()
            if PAGINATION.fullmatch(stripped) or (rows and CONTINUATION.fullmatch(stripped)):
                continue
            groups = coordinate_groups(line)
            if groups:
                if not rows and not saw_heading and page > 1 and (previous is None or page != previous + 1):
                    notes = ["The selection starts on coordinate rows. Include the preceding page to check the table boundary."]
                rows.append((page, line, groups))
                continue
            if result := finish():
                yield result
            if stripped:
                saw_heading = True
                context = [*context[-5:], stripped]
        previous = page

    issue = ("The selection ends on coordinate rows. Include the following PDF page to check the table boundary."
             if rows and previous < total_pages else None)
    if result := finish(issue):
        yield result
