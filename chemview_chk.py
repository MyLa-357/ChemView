#!/usr/bin/env python3
"""Built-in Gaussian binary checkpoint (.chk) to formatted checkpoint (.fchk).

The reader uses only the Python standard library.  It understands the 64-bit
directory used by Gaussian 09/16 x64 checkpoint files and writes a compatible
FChk subset containing geometry, metadata, energies, orbitals, densities,
connectivity and runtime arrays.  It never invokes Gaussian tools.
"""

from __future__ import annotations

import math
import struct
from pathlib import Path

from chemview_i18n import Message

WORD = 8
MARKER = -12345


class ChkError(ValueError):
    pass


def _fmt_real(value):
    if value is None or not math.isfinite(value):
        return 0.0
    return float(value)


class ChkFile:
    def __init__(self, source):
        path = Path(source)
        try:
            data = path.read_bytes()
        except OSError as exc:
            raise ChkError(str(exc)) from exc
        if len(data) < 0x20 + 32:
            raise ChkError(Message("CHK 文件太短。", "The CHK file is too short."))
        self.data = data
        self.path = path
        self.count = struct.unpack_from("<q", data, 0)[0]
        if not 1 <= self.count <= 4096 or len(data) < 0x20 + 32 * self.count:
            raise ChkError(Message("CHK 目录无效。", "Invalid CHK directory."))
        self.entries = {}
        for index in range(self.count):
            key, start, end, tail = struct.unpack_from("<4q", data, 0x20 + 32 * index)
            if key not in self.entries and start >= 0 and end >= start:
                self.entries[int(key)] = (int(start), int(end))

    def block(self, key):
        if key not in self.entries:
            return None
        start, end = self.entries[key]
        lo, hi = start * WORD, end * WORD
        if lo < 0 or hi > len(self.data):
            raise ChkError(Message("CHK 数据块 %s 超出文件范围。", "CHK block %s is outside the file.") % key)
        return lo, hi

    def ints(self, key, offset=0, count=None):
        block = self.block(key)
        if block is None:
            return []
        lo, hi = block
        available = (hi - lo) // WORD - offset
        if available <= 0:
            return []
        if count is None or count > available:
            count = available
        return list(struct.unpack_from("<%dq" % count, self.data, lo + offset * WORD))

    def doubles(self, key, offset=0, count=None):
        block = self.block(key)
        if block is None:
            return []
        lo, hi = block
        available = (hi - lo) // WORD - offset
        if available <= 0:
            return []
        if count is None or count > available:
            count = available
        return list(struct.unpack_from("<%dd" % count, self.data, lo + offset * WORD))

    def ascii(self, key, offset=0, count=None):
        block = self.block(key)
        if block is None:
            return ""
        lo, hi = block
        start = lo + offset * WORD
        end = hi if count is None else min(hi, start + count * WORD)
        return self.data[start:end].decode("latin-1", "replace")


def _clean_text(text):
    text = text.split("\x00", 1)[0]
    lines = [line.rstrip() for line in text.splitlines()]
    return "".join(lines).strip()


def _title_and_route(chk):
    raw = chk.ascii(502)
    if not raw:
        return "", ""
    words = raw[: 400 * WORD]
    title = _clean_text(words[4 * WORD:104 * WORD])
    route_part = words[104 * WORD:]
    route = _clean_text(route_part)
    # AO labels follow the route; stop at the first long run of spaces.
    route = route.split("   ", 1)[0].strip()
    return title, route


def _version(chk):
    return _clean_text(chk.ascii(801, 0, 6))


class FChkWriter:
    def __init__(self):
        self.lines = []

    def scalar_i(self, name, value):
        self.lines.append("%-40s   I     %12d" % (name[:40], int(value)))

    def scalar_r(self, name, value):
        self.lines.append("%-40s   R     %22.15E" % (name[:40], _fmt_real(value)))

    def scalar_c(self, name, value):
        self.lines.append("%-40s   C     %-12s" % (name[:40], str(value)[:12]))

    def array(self, name, kind, values):
        values = list(values)
        self.lines.append("%-40s   %s   N= %12d" % (name[:40], kind, len(values)))
        if kind == "I":
            for i in range(0, len(values), 6):
                self.lines.append("".join("%12d" % int(v) for v in values[i:i + 6]))
        elif kind == "R":
            for i in range(0, len(values), 5):
                self.lines.append("".join("%16.8E" % _fmt_real(v) for v in values[i:i + 5]))
        elif kind == "C":
            for i in range(0, len(values), 5):
                self.lines.append("".join("%-12s" % str(v)[:12] for v in values[i:i + 5]))

    def text(self, name, value, width=12, cells=None):
        value = str(value)
        cells = cells or max(1, math.ceil(len(value) / width))
        self.array(name, "C", [value[i * width:(i + 1) * width].ljust(width)
                               for i in range(cells)])

    def save(self, target):
        Path(target).write_text("\n".join(self.lines) + "\n", encoding="ascii", errors="replace")


def _metadata(chk):
    ints = chk.ints(997)
    # Gaussian 09 x64 writes -12346 here; Gaussian 16 x64 writes -12347.
    # The layout after the marker is the same for both.
    known_markers = (-12345, -12346, -12347, -12348)
    marker = ints[0] if ints else None
    if len(ints) < 12 or marker not in known_markers:
        raise ChkError(
            Message("无法识别 CHK 分子元数据块（标记=%s）。", "Unrecognized CHK molecule block (marker=%s).")
            % marker)
    n_atoms = ints[2]
    nbasis = ints[8]
    if n_atoms <= 0 or nbasis <= 0:
        raise ChkError(Message("CHK 元数据缺少原子数或基函数数。", "CHK metadata lacks atom/basis counts."))
    numbers = ints[20:20 + n_atoms]
    pos = 20 + n_atoms
    while pos < len(ints) and ints[pos] == -3:
        pos += 1
    n_charges = math.ceil(n_atoms / 5) * 5
    charges = chk.doubles(997, pos, n_charges)[:n_atoms]
    pos += n_charges
    coordinates = chk.doubles(997, pos, 3 * n_atoms)[:3 * n_atoms]
    if len(numbers) != n_atoms or len(coordinates) != 3 * n_atoms:
        raise ChkError(Message("CHK 原子坐标不完整。", "Incomplete CHK atom coordinates."))
    return {
        "n_atoms": n_atoms, "charge": int(ints[3]), "mult": int(ints[4]),
        "electrons": int(ints[7]), "alpha": int(ints[5]), "beta": int(ints[6]),
        "nbasis": nbasis, "nbsuse": int(ints[9]), "ndim": int(ints[10]),
        "numbers": numbers, "charges": charges, "coordinates": coordinates,
        "atomic_version": ints[1],
    }


def convert_chk(source, target):
    """Convert a Gaussian 09/16 x64 binary checkpoint to a formatted checkpoint."""
    chk = ChkFile(source)
    meta = _metadata(chk)
    title, route = _title_and_route(chk)
    version = _version(chk)
    info = chk.ints(993, 0, 9)
    genarr = chk.doubles(501, 0, 1000)
    ilsw = chk.ints(998, 0, 100)
    rlsw_count = ilsw[57] if 0 <= 57 < len(ilsw) and 0 < ilsw[57] < 100000 else 0
    rlsw = chk.doubles(998, 100, rlsw_count)

    fchk = FChkWriter()
    job = "SP"
    method = "RHF"
    basis = "Gen"
    if route:
        lower = route.lower()
        for candidate in ("opt", "freq", "scan", "irc"):
            if candidate in lower:
                job = candidate.upper()
                break
        for candidate in ("ub3lyp", "b3lyp", "b2plyp", "wb97x", "m062x", "mp2", "ccsd"):
            if candidate in lower:
                method = candidate.upper()
                break
        basis_match = route.split("/")[1].split()[0] if "/" in route else ""
        basis = basis_match[:30] or "Gen"
    fchk.lines.append("%-72s" % (title or "Generated by ChemView")[:72])
    fchk.lines.append("%-10s%-30s%-30s" % (job[:10], method[:30], basis[:30]))

    fchk.scalar_i("Number of atoms", meta["n_atoms"])
    fchk.array("Info1-9", "I", info)
    fchk.scalar_i("Charge", meta["charge"])
    fchk.scalar_i("Multiplicity", meta["mult"])
    fchk.scalar_i("Number of electrons", meta["electrons"])
    fchk.scalar_i("Number of alpha electrons", meta["alpha"])
    fchk.scalar_i("Number of beta electrons", meta["beta"])
    fchk.scalar_i("Number of basis functions", meta["nbasis"])
    fchk.scalar_i("Number of independent functions", meta["nbsuse"])
    # formchk always emits this scalar.  Chemcraft reads it as an integer and
    # fails with " ' ' is not a valid integer value" when it is absent.
    fchk.scalar_i("Number of point charges in /Mol/", 0)
    fchk.scalar_i("Number of translation vectors", meta["ndim"])
    fchk.array("Atomic numbers", "I", meta["numbers"])
    fchk.array("Nuclear charges", "R", meta["charges"])
    fchk.array("Current cartesian coordinates", "R", meta["coordinates"])

    fchk.scalar_i("Num ILSW", len(ilsw))
    fchk.array("ILSW", "I", ilsw)
    fchk.scalar_i("Num RLSW", len(rlsw))
    fchk.array("RLSW", "R", rlsw)

    # Connectivity: key 503 stores MxBond in the upper 32 bits of word 0,
    # followed by NBond, IBond and RBond arrays.  formchk writes these after
    # the ILSW/RLSW arrays, so keep the same order for third-party readers.
    conn = chk.ints(503)
    if conn:
        mxbond = (conn[0] >> 32) & 0xFFFFFFFF or conn[0]
        n_bond = conn[1:1 + meta["n_atoms"]]
        ib_count = mxbond * meta["n_atoms"]
        ib_start = 1 + meta["n_atoms"]
        rb_start = ib_start + ib_count
        ibond = chk.ints(503, ib_start, ib_count)
        rbond = chk.doubles(503, rb_start, ib_count)
        if len(n_bond) == meta["n_atoms"] and len(ibond) == ib_count:
            fchk.scalar_i("MxBond", mxbond)
            fchk.array("NBond", "I", n_bond)
            fchk.array("IBond", "I", ibond)
            fchk.array("RBond", "R", rbond)

    fchk.scalar_r("Virial Ratio", genarr[0] if len(genarr) > 0 else 0.0)
    fchk.scalar_r("SCF Energy", genarr[31] if len(genarr) > 31 else 0.0)
    fchk.scalar_r("Total Energy", genarr[31] if len(genarr) > 31 else 0.0)
    fchk.scalar_r("RMS Density", genarr[22] if len(genarr) > 22 else 0.0)
    fchk.scalar_i("Job Status", int(genarr[60]) if len(genarr) > 60 else 1)
    fchk.scalar_i("Nuclear derivative order", int(genarr[61]) if len(genarr) > 61 else 0)
    fchk.scalar_i("IOpCl", 0)
    fchk.scalar_i("IROHF", 1 if meta["alpha"] != meta["beta"] else 0)

    energies = chk.doubles(0, 16, meta["nbasis"])
    if len(energies) == meta["nbasis"]:
        fchk.array("Alpha Orbital Energies", "R", energies)
    coeff_count = meta["nbasis"] * meta["nbasis"]
    coeffs = chk.doubles(524, 0, coeff_count)
    if len(coeffs) == coeff_count:
        fchk.array("Alpha MO coefficients", "R", coeffs)
    density_count = meta["nbasis"] * (meta["nbasis"] + 1) // 2
    density = chk.doubles(603, 1, density_count)
    if len(density) == density_count:
        fchk.array("Total SCF Density", "R", density)

    fchk.save(target)
    return {
        "atoms": meta["n_atoms"], "basis": meta["nbasis"],
        "version": version, "sections": len(fchk.lines),
    }


def describe(source):
    """Return a short summary without writing an FChK file."""
    chk = ChkFile(source)
    meta = _metadata(chk)
    title, route = _title_and_route(chk)
    return {"atoms": meta["n_atoms"], "title": title, "route": route,
            "version": _version(chk)}
