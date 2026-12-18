"""User-configured model API and candidate structure preview."""

from dataclasses import dataclass
import ipaddress
import json
import math
from pathlib import Path
import re
from urllib.parse import urlsplit, urlunsplit

import numpy as np
from PySide6.QtCore import QSettings, QUrl, Qt
from PySide6.QtNetwork import QNetworkAccessManager, QNetworkReply, QNetworkRequest
from PySide6.QtWidgets import (
    QComboBox, QFileDialog, QFormLayout, QHBoxLayout, QLabel,
    QLineEdit, QPlainTextEdit, QPushButton, QSplitter, QVBoxLayout, QWidget,
)

from chemview_i18n import Message, bind_text, display, error_text, text_widget


BUILD_SYSTEM = (
    'Return one JSON object, with "structures": a list of candidate geometries. Each record '
    'must have "name" and "atoms", with each atom [element_symbol, x, y, z] in Cartesian angstroms. '
    'For a periodic candidate include "cell": three lattice vectors in angstroms, and otherwise omit "cell". '
    'Use only plausible initial coordinates. If the description is ambiguous or cannot be represented, '
    'return an empty list and "message" explaining the missing details. Do not return commands, filenames, '
    'program input, charge, multiplicity or claims of optimization. Return JSON without extra commentary.'
)
@dataclass
class Candidate:
    name: str
    atoms: list
    note: str
    cell: list | None = None


def endpoint_url(value):
    parsed = urlsplit(value.strip())
    if parsed.username or parsed.password or not parsed.hostname or parsed.query or parsed.fragment:
        raise ValueError("Enter an API URL without credentials, a query, or a fragment.")
    if parsed.scheme == "http":
        host = parsed.hostname
        try:
            local = ipaddress.ip_address(host).is_loopback
        except ValueError:
            local = host == "localhost"
        if not local:
            raise ValueError("Use HTTPS for a remote endpoint, or HTTP for localhost.")
    elif parsed.scheme != "https":
        raise ValueError("Enter an HTTPS API URL, or an HTTP localhost URL.")
    path = parsed.path.rstrip("/")
    if not path:
        path = "/v1"
    if not path.endswith("/chat/completions"):
        path += "/chat/completions"
    return urlunsplit((parsed.scheme, parsed.netloc, path, "", ""))


def model_json(answer):
    content = answer["choices"][0]["message"]["content"]
    if not isinstance(content, str):
        raise ValueError("The API response has no text content.")
    cleaned = re.sub(r"\A\s*\x60\x60\x60(?:json)?\s*|\s*\x60\x60\x60\s*\Z", "", content.strip(), flags=re.I)
    result = json.loads(cleaned)
    if not isinstance(result, dict):
        raise ValueError("The model did not return a JSON object.")
    return result


def model_candidates(data, to_z):
    entries = data.get("structures")
    if not isinstance(entries, list):
        raise ValueError("The model response has no structures list.")
    result = []
    for entry in entries:
        if not isinstance(entry, dict):
            raise ValueError("Invalid candidate record.")
        name = entry.get("name", "")
        values = entry.get("atoms")
        if not isinstance(name, str) or not name.strip() or not isinstance(values, list) or not 1 <= len(values) <= 3000:
            raise ValueError("A candidate must have a name and 1–3000 atoms.")
        atoms = []
        for row in values:
            if (not isinstance(row, list) or len(row) != 4 or not isinstance(row[0], str)
                    or not re.fullmatch(r"[A-Z][a-z]?", row[0]) or not to_z(row[0])
                    or any(type(value) not in (int, float) or not math.isfinite(value) for value in row[1:])):
                raise ValueError("A candidate contains an invalid element or coordinate.")
            atoms.append([to_z(row[0]), *map(float, row[1:])])
        position = np.asarray([row[1:] for row in atoms])
        for i, point in enumerate(position[:-1]):
            if np.any(np.linalg.norm(position[i+1:] - point, axis=1) < 0.35):
                raise ValueError(f"Candidate '{name}' has overlapping atoms (separation below 0.35 Å).")
        cell = entry.get("cell")
        if cell is not None:
            matrix = np.asarray(cell, dtype=float)
            if matrix.shape != (3, 3) or not np.isfinite(matrix).all() or abs(np.linalg.det(matrix)) < 1e-8:
                raise ValueError("Invalid periodic cell.")
            cell = matrix.tolist()
        result.append(Candidate(" ".join(name.split())[:150], atoms, "AI-generated initial structure; unoptimized", cell))
    return result


def xyz_text(item, symbols):
    comment = f"{item.name} | {item.note}"
    if item.cell:
        lattice = " ".join(f"{v:.16g}" for vector in item.cell for v in vector)
        comment = f'Lattice="{lattice}" Properties=species:S:1:pos:R:3 pbc="T T T" ' + comment
    return f"{len(item.atoms)}\n{comment}\n" + "".join(
        f"{symbols[z]:3s} {x:.16g} {y:.16g} {zc:.16g}\n" for z, x, y, zc in item.atoms)


def filename_for(name):
    safe = re.sub(r'[\x00-\x1f<>:"/\\|?*]', "_", name).strip(" .")[:115].rstrip(" .") or "structure"
    if re.fullmatch(r"(?:CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])(?:\..*)?", safe, re.I):
        safe = "_" + safe
    return safe


class StructureBuilder(QWidget):
    def __init__(self, main, to_z, symbols, bonds):
        super().__init__(main)
        self.to_z, self.symbols, self.bonds = to_z, symbols, bonds
        self.settings = QSettings("ChemView", "ChemView")
        self.client = QNetworkAccessManager(self)
        self.reply = None
        self.items = []
        self.endpoint = QLineEdit(self.settings.value("ai/endpoint", "", type=str))
        self.endpoint.setPlaceholderText("https://provider.example/v1")
        self.model = QLineEdit(self.settings.value("ai/model", "", type=str))
        self.key = QLineEdit()
        self.key.setEchoMode(QLineEdit.EchoMode.Password)
        form = QFormLayout()
        for label, edit in ((Message("API 地址", "API URL"), self.endpoint), (Message("模型 ID", "Model ID"), self.model),
                            (Message("API 密钥（仅当前会话）", "API Key (This Session)"), self.key)):
            form.addRow(text_widget(QLabel, label), edit)
        self.prompt = QPlainTextEdit()
        self.prompt.setMinimumHeight(150)
        bind_text(self.prompt, "setPlaceholderText", Message(
            "描述要构建的初始结构，例如：水分子。", "Describe an initial structure, for example: a water molecule."))
        left = QWidget()
        left_layout = QVBoxLayout(left)
        left_layout.addLayout(form)
        left_layout.addWidget(self.prompt, 1)
        action = QHBoxLayout()
        self.send = self.button(action, Message("发送到 API", "Send to API"), self.send_to_api)
        self.send.setProperty("primary", True)
        self.cancel = self.button(action, Message("取消请求", "Cancel Request"), self.abort)
        self.cancel.setEnabled(False)
        action.addStretch(1)
        left_layout.addLayout(action)
        self.info = QLabel()
        self.info.setTextFormat(Qt.TextFormat.PlainText)
        self.info.setWordWrap(True)
        self.info.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        left_layout.addWidget(self.info)
        self.view = type(main.view)()
        self.view.setMinimumSize(420, 340)
        right = QWidget()
        right_layout = QVBoxLayout(right)
        self.selection = QComboBox()
        self.selection.currentIndexChanged.connect(self.show_candidate)
        right_layout.addWidget(self.selection)
        right_layout.addWidget(self.view, 1)
        footer = QHBoxLayout()
        self.save_one = self.button(footer, Message("导出当前 XYZ…", "Export Current XYZ…"), self.export_current)
        self.save_all = self.button(footer, Message("导出全部 XYZ…", "Export All XYZ…"), self.export_all)
        footer.addStretch(1)
        right_layout.addLayout(footer)
        body = QSplitter(Qt.Orientation.Horizontal)
        body.addWidget(left)
        body.addWidget(right)
        body.setSizes([550, 610])
        QVBoxLayout(self).addWidget(body)
        self.set_items([])

    @staticmethod
    def button(layout, title, slot):
        button = text_widget(QPushButton, title)
        button.clicked.connect(slot)
        layout.addWidget(button)
        return button

    def status(self, message):
        bind_text(self.info, "setText", message)

    def send_to_api(self):
        if self.reply is not None:
            return
        try:
            url = endpoint_url(self.endpoint.text())
            model = self.model.text().strip()
            prompt = self.prompt.toPlainText().strip()
            if not model:
                raise ValueError("Enter the provider's model ID.")
            if not prompt:
                raise ValueError("Describe the structure to build.")
            request = QNetworkRequest(QUrl(url))
            request.setHeader(QNetworkRequest.KnownHeaders.ContentTypeHeader, "application/json")
            request.setAttribute(QNetworkRequest.Attribute.RedirectPolicyAttribute,
                                 QNetworkRequest.RedirectPolicy.ManualRedirectPolicy)
            request.setTransferTimeout(90_000)
            if key := self.key.text().strip():
                request.setRawHeader(b"Authorization", ("Bearer " + key).encode("utf-8"))
            payload = {"model": model, "messages": [
                {"role": "system", "content": BUILD_SYSTEM},
                {"role": "user", "content": prompt},
            ]}
            reply = self.client.post(request, json.dumps(payload, ensure_ascii=False).encode("utf-8"))
        except ValueError as exc:
            self.status(error_text(exc))
            return
        self.settings.setValue("ai/endpoint", self.endpoint.text().strip())
        self.settings.setValue("ai/model", model)
        self.reply = reply
        self.send.setEnabled(False)
        self.cancel.setEnabled(True)
        self.status(Message("等待 %s 返回结果…", "Waiting for %s…") % QUrl(url).host())
        reply.finished.connect(lambda: self.receive(reply, model))

    def receive(self, reply, model):
        self.reply = None
        self.send.setEnabled(True)
        self.cancel.setEnabled(False)
        try:
            code = reply.attribute(QNetworkRequest.Attribute.HttpStatusCodeAttribute)
            if reply.error() == QNetworkReply.NetworkError.OperationCanceledError:
                raise ValueError(Message("请求已取消。", "Request cancelled."))
            if code is not None and not 200 <= code < 300:
                raise ValueError(Message("API 返回 HTTP %d，请检查地址、密钥和模型 ID。",
                                         "API returned HTTP %d. Check the URL, key, and model ID.") % code)
            if reply.error() != QNetworkReply.NetworkError.NoError:
                raise ValueError(reply.errorString())
            data = model_json(json.loads(bytes(reply.readAll())))
            items = model_candidates(data, self.to_z)
            for item in items:
                item.note += f"; model: {model[:120]}"
            if not items:
                raise ValueError(str(data.get("message") or "No matching structures were returned.")[:500])
            self.set_items(items)
        except (ValueError, TypeError, KeyError, IndexError, OverflowError) as exc:
            self.status(error_text(exc))
        finally:
            reply.deleteLater()

    def abort(self):
        if self.reply is not None:
            self.reply.abort()

    def set_items(self, items):
        self.items = items
        self.selection.blockSignals(True)
        self.selection.clear()
        self.selection.addItems([item.name for item in items])
        self.selection.blockSignals(False)
        self.save_one.setEnabled(bool(items))
        self.save_all.setEnabled(bool(items))
        self.show_candidate(self.selection.currentIndex())

    def show_candidate(self, index):
        if index < 0:
            self.view.set_data({"frames": []})
            return
        item = self.items[index]
        frame = {"label": item.name, "atoms": item.atoms, "energy": None,
                 "bonds": [] if item.cell else self.bonds(item.atoms)}
        if item.cell:
            frame["cell"] = item.cell
        self.view.set_data({"frames": [frame]})
        self.view.reset_camera()
        self.status(Message("%d 个结构 · %d 个原子 · %s", "%d structures · %d atoms · %s")
                    % (len(self.items), len(item.atoms), item.note))

    def export_current(self):
        if not self.items:
            return
        item = self.items[self.selection.currentIndex()]
        name, _ = QFileDialog.getSaveFileName(self, "XYZ", filename_for(item.name) + ".xyz", "XYZ (*.xyz)")
        if not name:
            return
        path = Path(name if name.lower().endswith(".xyz") else name + ".xyz")
        try:
            path.write_text(xyz_text(item, self.symbols), encoding="utf-8")
            self.status(Message("已保存 %s", "Saved %s") % str(path))
        except OSError as exc:
            self.status(error_text(exc))

    def export_all(self):
        folder = QFileDialog.getExistingDirectory(self, display(Message("保存全部 XYZ", "Save All XYZ Files")))
        if not folder:
            return
        try:
            for item in self.items:
                stem = filename_for(item.name)
                index = 1
                while True:
                    suffix = f"_{index}" if index > 1 else ""
                    target = Path(folder) / (stem + suffix + ".xyz")
                    try:
                        with target.open("x", encoding="utf-8") as output:
                            output.write(xyz_text(item, self.symbols))
                        break
                    except FileExistsError:
                        index += 1
            self.status(Message("已导出 %d 个 XYZ 文件。", "Exported %d XYZ files.") % len(self.items))
        except OSError as exc:
            self.status(error_text(exc))
