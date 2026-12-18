"""SI extraction workflow, manual review and CLI. Adapted from si_extract.py."""

import argparse
from copy import deepcopy
from datetime import datetime, timezone
from hashlib import file_digest
from importlib.util import find_spec
import json
import os
from pathlib import Path
import re
from shutil import copyfileobj
import sys
from tempfile import NamedTemporaryFile, TemporaryDirectory

from pypdf import PdfReader
from pypdf.errors import PdfReadError

from chemview_gaussian_input import gaussian_card_requirements
from chemview_si_ai import ExtractionError, api_settings, call_llm
from chemview_si_local import local_tables
from chemview_si_validation import SOURCE_ATOM, coordinate_unit, normalize_atoms, source_issues, validate

SLURM_TEMPLATE = """#!/bin/sh
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --ntasks-per-node=16
#SBATCH --partition=p1
#SBATCH --output=%j.out
#SBATCH --error=%j.err
export g09root="/data/app/gaussian/G09-E01"
INPUTFILE=__GJF__
OUTPUTFILE=__LOG__
source $g09root/g09/bsd/g09.profile
export PATH=$g09root/g09:$PATH
mkdir -p /tmp/$SLURM_JOB_ID
export GAUSS_SCRDIR=/tmp/$SLURM_JOB_ID
echo The job start time at: `date`
g09 < ${INPUTFILE} > ${OUTPUTFILE}
rm -rf $GAUSS_SCRDIR
echo The job end time at: `date`
"""


def parse_pages(spec, count):
    if not spec:
        return list(range(1, count + 1))
    selected = set()
    for part in spec.split(","):
        matched = re.fullmatch(r"\s*(\d+)(?:\s*[-–]\s*(\d+))?\s*", part)
        if not matched:
            raise ValueError("Use a PDF page range such as 117-119,122.")
        start, end = int(matched[1]), int(matched[2] or matched[1])
        if not 1 <= start <= end <= count:
            raise ValueError(f"Page numbers must be between 1 and {count}.")
        selected.update(range(start, end + 1))
    return sorted(selected)


def read_source_pages(path, page_range=None):
    is_pdf = path.suffix.lower() == ".pdf"
    if is_pdf:
        with path.open("rb") as source:
            pdf = PdfReader(source)
            count = len(pdf.pages)
            pages = [(number, pdf.pages[number - 1].extract_text(
                extraction_mode="layout", layout_mode_space_vertically=False) or "")
                     for number in parse_pages(page_range, count)]
    else:
        count = 1
        parse_pages(page_range, count)
        pages = [(1, path.read_text(encoding="utf-8-sig"))]
    if not any(has_text(text) for _, text in pages):
        raise ValueError("The selected PDF pages have no usable text layer. Run OCR first." if is_pdf
                         else "The selected text file contains no usable text.")
    return pages, count


def read_pdf_pages(path, page_range=None):
    return read_source_pages(path, page_range)[0]


def has_text(text):
    content = re.sub(r"(?m)^\s*(?:S?\d+|[ivxlcdm]+)\s*$", "", text).strip()
    return bool(SOURCE_ATOM.search(content) or len(re.findall(r"\w+", content)) >= 6)


def chunk_pages(pages, limit):
    """Keep page boundaries and reuse recent adjoining pages for long tables."""
    batch = []
    size = 0
    for number, text in pages:
        piece = f"\n[page {number}]\n{text}"
        if batch and (size + len(piece) > limit or batch[-1][0] + 1 != number):
            yield batch[0][0], batch[-1][0], "".join(value for _, value in batch)
            overlap = batch[-2:] if batch[-1][0] + 1 == number else []
            while overlap and sum(len(x[1]) for x in overlap) + len(piece) > limit:
                overlap = overlap[1:]
            batch = overlap
            size = sum(len(x[1]) for x in batch)
        batch.append((number, piece))
        size += len(piece)
    if batch:
        yield batch[0][0], batch[-1][0], "".join(value for _, value in batch)


def review_record(record):
    raw = record["extracted"]
    issues = [*record["source_issues"], *record.get("local_issues", [])]
    effective = deepcopy(raw)
    if isinstance(effective, dict):
        changes = record.get("review_overrides", {})
        for key in ("charge", "multiplicity"):
            if key in changes:
                effective[key] = changes[key]
        if "unit" in changes and isinstance(effective.get("coordinates"), dict):
            effective["coordinates"]["unit"] = changes["unit"]
    issues.extend(validate(effective))
    record["issues"] = issues
    record["status"] = "needs_review" if issues else "ok"
    if isinstance(effective, dict):
        coord = effective.get("coordinates")
        if isinstance(coord, dict) and coordinate_unit(coord.get("unit")):
            atoms, errors = normalize_atoms(effective)
            if not errors:
                record["coordinates_angstrom"] = atoms
                return effective
    record.pop("coordinates_angstrom", None)
    return effective


def pdf_sha256(pdf):
    with pdf.open("rb") as file:
        return file_digest(file, "sha256").hexdigest()


def write_report(path, report, *, replace=False):
    text = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    if not replace:
        with path.open("x", encoding="utf-8", newline="\n") as output:
            output.write(text)
        return
    with NamedTemporaryFile(mode="w", encoding="utf-8", newline="\n",
                            dir=path.parent, delete=False) as output:
        temp = Path(output.name)
        try:
            output.write(text)
        except OSError:
            output.close()
            temp.unlink(missing_ok=True)
            raise
    try:
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def transcribe(pages, count, report, local, progress):
    if local:
        if progress:
            progress("Reading coordinate tables locally…")
        for structure, issues in local_tables(pages, total_pages=count):
            source = structure["source_pages"]
            yield structure, source[0], source[-1], issues
        return
    limit = int(os.environ.get("SI_CHUNK_CHARS", "12000"))
    if limit < 1000:
        raise ValueError("SI_CHUNK_CHARS must be at least 1000.")
    for start, end, text in chunk_pages(pages, limit):
        if progress:
            progress(f"Transcribing pages {start}–{end} with the API…")
        try:
            raw = call_llm(text, start, end)
        except ExtractionError as exc:
            report["failed_chunks"].append({"pages": [start, end], "error": str(exc)})
        else:
            yield from ((record, start, end, []) for record in raw)


def extract(pdf, outdir, page_range=None, progress=None, *, local=False):
    pdf = pdf.resolve()
    outdir = outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    destination = outdir / "extracted.json"
    if destination.exists():
        raise ValueError("extracted.json already exists. Choose a new output folder or use --review.")
    if progress:
        progress("Reading the SI text…")
    pages, count = read_source_pages(pdf, page_range)
    endpoint, model = (None, None) if local else api_settings()[1:]
    metadata = {"pdf": str(pdf), "pdf_sha256": pdf_sha256(pdf), "pdf_pages": [n for n, _ in pages],
                "source_format": "pdf" if pdf.suffix.lower() == ".pdf" else "text",
                "extraction_mode": "local" if local else "api",
                "model": model, "endpoint": endpoint, "time": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    report = {"format": "chemview.si-extraction.v1", "source": metadata, "failed_chunks": [],
              "pages_without_usable_text": [n for n, text in pages if not has_text(text)],
              "optional_checks": {"smiles": "rdkit" if find_spec("rdkit") is not None else "RDKit unavailable"},
              "structures": []}
    seen = set()
    source_text = dict(pages)
    for comp, start, end, issues in transcribe(pages, count, report, local, progress):
        submitted = {page: body for page, body in source_text.items() if start <= page <= end}
        if not local and isinstance(comp, dict):
            fingerprint = json.dumps([comp.get(key) for key in (
                "label", "coordinates", "formula", "charge", "multiplicity", "source_page")],
                sort_keys=True, ensure_ascii=False, allow_nan=False)
            if fingerprint in seen:
                continue
            seen.add(fingerprint)
        page = comp.get("source_page") if isinstance(comp, dict) else None
        label = comp.get("label") if isinstance(comp, dict) else None
        index = len(report["structures"]) + 1
        record = {"id": index, "label": label if isinstance(label, str) and label.strip() else f"compound_{index}",
                  "extracted": comp, "source_page": page, "source_issues": source_issues(comp, submitted),
                  "local_issues": issues, "_source": {"chunk": [start, end], "pdf": str(pdf), "model": model}}
        review_record(record)
        report["structures"].append(record)
    write_report(destination, report)
    return report, destination


def load_for_review(path):
    with path.open(encoding="utf-8") as handle:
        report = json.load(handle)
    if report.get("format") != "chemview.si-extraction.v1":
        raise ValueError("This is not a ChemView extracted.json report.")
    meta = report["source"]
    pdf = Path(meta["pdf"])
    if pdf_sha256(pdf) != meta["pdf_sha256"]:
        raise ValueError("The original PDF has changed. Extract the structures again.")
    selected, count = read_source_pages(pdf, ",".join(map(str, meta["pdf_pages"])))
    pages = dict(selected)
    local = list(local_tables(selected, total_pages=count)) if meta.get("extraction_mode") == "local" else None
    for index, record in enumerate(report["structures"]):
        start, end = record["_source"]["chunk"]
        record["source_issues"] = source_issues(record["extracted"],
                                                {n: value for n, value in pages.items() if start <= n <= end})
        if local is not None:
            if index >= len(local) or local[index][0] != record["extracted"]:
                raise ValueError("A local table no longer matches its source. Extract it again.")
            record["local_issues"] = local[index][1]
        review_record(record)
    return report


def apply_review(record, changes):
    if set(changes) - {"unit", "charge", "multiplicity"}:
        raise ValueError("Review overrides may contain only unit, charge and multiplicity.")
    if "unit" in changes and coordinate_unit(changes["unit"]) is None:
        raise ValueError("Review unit must be Angstrom or Bohr.")
    if any(type(changes[key]) is not int for key in ("charge", "multiplicity") if key in changes):
        raise ValueError("Charge and multiplicity overrides must be integers.")
    record["review_overrides"] = changes
    review_record(record)


def safe_name(label):
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", label).strip(" ._")[:100] or "structure"
    if re.fullmatch(r"(?:CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])(?:\..*)?", name, re.I):
        name = "_" + name
    return name


def coordinate_lines(atoms):
    return [f"{a['element']:<3} " + " ".join(f"{v:.15g}" for v in a["xyz"]) for a in atoms]


def write_xyz(path, comp, atoms):
    title = " ".join(str(comp.get("label") or "Extracted from SI").splitlines())
    lines = [str(len(atoms)), title, *coordinate_lines(atoms)]
    with path.open("x", encoding="utf-8", newline="\n") as output:
        output.write("\n".join(lines) + "\n")


def gaussian_route(level, cards=""):
    if "\n" in level or "\r" in level or not level.strip():
        raise ValueError("Supply a single, nonempty Gaussian route line.")
    value = level.strip()
    if not value.startswith("#"):
        value = "# " + value
    body = re.sub(r"^#(?:[pPnNtT]\s+)?\s*", "", value)
    if not body or not body.isascii() or "%" in body or "#" in body:
        raise ValueError("Enter a single valid ASCII Gaussian route.")
    if re.search(r"(?i)\bunits?\s*=?\s*\(?\s*(?:bohrs?|au|a0)\b", body):
        raise ValueError("The written Cartesian coordinates are in Å. Use an Å route.")
    if not cards.isascii() or any(not (c.isprintable() or c in "\n\r\t") for c in cards):
        raise ValueError("Gaussian input cards must contain only ASCII text.")
    if "--link1--" in (body + "\n" + cards).lower():
        raise ValueError("Export a single Gaussian job without a Link1 separator.")
    basis, ecp, _ = gaussian_card_requirements(value)
    extra = cards.replace("\r\n", "\n").replace("\r", "\n").strip()
    uses_include = any(line.lstrip().startswith("@") for line in extra.splitlines())
    terminators = list(re.finditer(r"(?m)^[ \t]*\*{4}[ \t]*$", extra))
    basis_end = terminators[-1].end() if terminators else -1
    if basis and basis_end < 0 and not uses_include:
        raise ValueError("Provide the basis blocks required by Gen or GenECP in the additional input field.")
    if ecp and (not extra or (basis and basis_end >= 0 and not extra[basis_end:].strip())):
        raise ValueError("Provide the ECP section required by GenECP or Pseudo=Read after the basis blocks.")
    if ecp and basis and basis_end >= 0 and not re.match(r"\n[ \t]*\n", extra[basis_end:]):
        raise ValueError("Leave a blank line between the last basis block and the ECP section.")
    return value


def write_gjf(path, comp, atoms, level, cards=""):
    charge, mult = comp["charge"], comp["multiplicity"]
    label = " ".join(str(comp.get("label") or "Extracted from SI").split())
    label = label.encode("ascii", "replace").decode("ascii")
    cards = cards.replace("\r\n", "\n").replace("\r", "\n").strip("\n \t")
    lines = [f"%chk={path.stem}.chk", "%nprocshared=16", gaussian_route(level, cards),
             "", label, "", f"{charge} {mult}", *coordinate_lines(atoms), "", ""]
    with path.open("x", encoding="ascii", newline="\n") as output:
        output.write("\n".join(lines))
        if cards:
            output.write(cards + "\n\n")


def write_slurm(path, gjf_name):
    if not re.fullmatch(r"[A-Za-z0-9_.-]+\.gjf", gjf_name):
        raise ValueError("Unsafe filename for the fixed Slurm template.")
    text = SLURM_TEMPLATE.replace("INPUTFILE=__GJF__\n", f"INPUTFILE={gjf_name}\n").replace(
        "OUTPUTFILE=__LOG__\n", f"OUTPUTFILE={gjf_name[:-4]}.log\n")
    with path.open("x", encoding="utf-8", newline="\n") as output:
        output.write(text)


def export_structure(record, outdir, level, *, confirmed=False):
    return export_structures([record], outdir, xyz=True, gjf=True, slurm=True, level=level,
                             confirmed=confirmed)


def export_structures(records, outdir, *, xyz=False, gjf=False, slurm=False, level="", cards="", confirmed=False):
    if not confirmed:
        raise ValueError("Human confirmation is required.")
    if not records or not (xyz or gjf) or (slurm and not gjf):
        raise ValueError("Select structures and at least one export format.")
    route = gaussian_route(level, cards) if gjf else ""
    prepared = []
    for record in records:
        comp = review_record(record)
        if record["status"] != "ok":
            raise ValueError(f"Resolve validation issues for {record['label']} before exporting.")
        prepared.append((safe_name(record["label"]), comp, record["coordinates_angstrom"]))

    # Stage the batch before publishing it. Exclusive creation protects existing exports.
    with TemporaryDirectory(dir=outdir) as temporary:
        staging = Path(temporary)
        filenames = []
        reserved = {path.name.casefold() for path in outdir.iterdir()}
        for base, comp, atoms in prepared:
            index = 1
            while True:
                stem = base if index == 1 else f"{base}_{index}"
                jobs = []
                if xyz:
                    jobs.append((f"{stem}.xyz", write_xyz, (comp, atoms)))
                if gjf:
                    jobs.append((f"{stem}.gjf", write_gjf, (comp, atoms, route, cards)))
                if slurm:
                    jobs.append((f"run_{stem}.sh", write_slurm, (f"{stem}.gjf",)))
                if not any(name.casefold() in reserved for name, _, _ in jobs):
                    break
                index += 1
            for name, writer, args in jobs:
                writer(staging / name, *args)
                reserved.add(name.casefold())
                filenames.append(name)

        created = []
        try:
            for name in filenames:
                path = outdir / name
                with (staging / name).open("rb") as source, path.open("xb") as destination:
                    created.append(path)
                    copyfileobj(source, destination)
        except OSError:
            for path in created:
                path.unlink(missing_ok=True)
            raise
    return tuple(created)


def main(argv=None):
    cli = argparse.ArgumentParser(description="Extract and review molecular structures from an SI PDF.")
    cli.add_argument("pdf", nargs="?", type=Path)
    cli.add_argument("-o", "--outdir", type=Path, default=Path("si_out"))
    cli.add_argument("--pages", help="PDF page numbers, e.g. 117-119 or 117,120-121")
    cli.add_argument("--no-write", action="store_true", help="Write extracted.json only.")
    cli.add_argument("--local", action="store_true", help="Read coordinate tables locally, without an AI API.")
    cli.add_argument("--review", type=Path, help="Resume review of an existing extracted.json report.")
    cli.add_argument("--level", help="Gaussian route for manually confirmed exports.")
    args = cli.parse_args(argv)
    if (args.pdf is None) == (args.review is None):
        cli.error("Supply a PDF or --review extracted.json.")
    try:
        if args.review:
            report_path = args.review.resolve()
            report = load_for_review(report_path)
        else:
            report, report_path = extract(args.pdf, args.outdir, args.pages,
                                          lambda msg: print(msg, file=sys.stderr), local=args.local)
        records = report["structures"]
        print(f"Report: {report_path}")
        for record in records:
            print(f"{record['id']:3} {record['status']:12} {record['label']}")
            for issue in record["issues"]:
                print("    " + issue)
        for chunk in report["failed_chunks"]:
            print(chunk["error"], file=sys.stderr)
        if report["pages_without_usable_text"]:
            print(f"Pages without usable text: {report['pages_without_usable_text']}. Run OCR if needed.", file=sys.stderr)
        if args.no_write:
            return int(bool(report["failed_chunks"]))
        if not sys.stdin.isatty():
            print("Structure export requires an interactive review terminal. Only JSON was written.")
            return int(bool(report["failed_chunks"]))
        for record in records:
            if record["status"] != "ok" or not args.level:
                continue
            if input(f"Type EXPORT to write {record['label']} with route {args.level!r}: ").strip() == "EXPORT":
                print(*(str(path) for path in export_structure(
                    record, report_path.parent, args.level, confirmed=True)), sep="\n")
        if not args.level and any(record["status"] == "ok" for record in records):
            print("To export reviewed records, use --review extracted.json --level '<Gaussian route>'.")
        return int(bool(report["failed_chunks"]))
    except (ExtractionError, OSError, ValueError, TypeError, KeyError, PdfReadError) as exc:
        print(f"SI extraction: {exc}", file=sys.stderr)
        return 1
    except (EOFError, KeyboardInterrupt):
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
