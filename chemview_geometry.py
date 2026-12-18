"""Geometry shared by molecule comparisons and structure exports."""

import re

import numpy as np

from chemview_i18n import Message


def coordinate_fields(values):
    """Shortest decimal text that preserves the parsed float on rereading."""
    return [repr(float(value)) for value in values]


def atom_signature(atoms):
    return tuple(atom[0] for atom in atoms)


def matching_pairs(reference, moving, specification):
    if not specification.strip():
        if atom_signature(reference) != atom_signature(moving):
            raise ValueError(Message("原子数或元素顺序不同，请输入原子配对。",
                                     "Atom counts or element order differ. Enter explicit atom pairs."))
        return list(zip(range(len(reference)), range(len(moving))))
    numbers = re.split(r"[,，;\s]+", re.sub(r"\s*[:：]\s*", ":", specification.strip()))
    pairs = []
    for token in numbers:
        match = re.fullmatch(r"([0-9]+)(?::([0-9]+))?", token)
        if not match:
            raise ValueError(Message("配对格式示例为 1:4, 2:6, 3:7。", "Example atom pairs: 1:4, 2:6, 3:7."))
        a, b = int(match[1]) - 1, int(match[2] or match[1]) - 1
        if not (0 <= a < len(reference) and 0 <= b < len(moving)) or reference[a][0] != moving[b][0]:
            raise ValueError(Message("配对原子 %d:%d 越界或元素不同。",
                                     "Pair %d:%d is out of range or uses different elements.") % (a + 1, b + 1))
        pairs.append((a, b))
    if any(len(set(column)) != len(pairs) for column in zip(*pairs)):
        raise ValueError(Message("同一个原子不能重复参与配对。", "Each atom can be paired only once."))
    return pairs


def fit_structure(reference, moving, pairs):
    """Fit selected atom pairs using a proper rotation, and move all mobile atoms."""
    a, b = np.asarray(reference, dtype=float)[:, 1:4], np.asarray(moving, dtype=float)[:, 1:4]
    i, j = np.asarray(pairs, dtype=int).reshape(-1, 2).T
    if len(i) < 3:
        raise ValueError(Message("叠合至少需要三对不共线原子。", "Overlay requires at least three noncollinear atom pairs."))
    ac, bc = a[i].mean(axis=0), b[j].mean(axis=0)
    u, singular, vt = np.linalg.svd((b[j] - bc).T @ (a[i] - ac))
    if singular[1] <= max(1e-12, singular[0] * 1e-10):
        raise ValueError(Message("配对原子近似共线，请换用其他原子。", "The paired atoms are nearly collinear. Select other atoms."))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    aligned = (b - bc) @ (u @ vt) + ac
    distances = np.linalg.norm(a[i] - aligned[j], axis=1)
    return [[atom[0], *xyz] for atom, xyz in zip(moving, aligned.tolist())], distances
