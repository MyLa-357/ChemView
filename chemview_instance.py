"""Coordinate ChemView launches across shortcuts and working directories."""

import ctypes
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from time import monotonic, sleep

from PySide6.QtCore import QLockFile, QObject, QTimer, Signal
from PySide6.QtNetwork import QLocalServer, QLocalSocket


class ApplicationInstance(QObject):
    open_requested = Signal(str)
    MAX_REQUEST = 256 * 1024

    def __init__(self, directory):
        super().__init__()
        directory = Path(directory).resolve()
        directory.mkdir(parents=True, exist_ok=True)
        self.lock = QLockFile(str(directory / "instance.lock"))
        self.lock.setStaleLockTime(0)
        digest = sha256(os.path.normcase(str(directory)).encode("utf-8")).hexdigest()[:24]
        self.channel = f"ChemView-{digest}"
        self.server = QLocalServer(self)
        self.server.setSocketOptions(QLocalServer.SocketOption.UserAccessOption)
        self.server.newConnection.connect(self.accept_connections)

    def start(self, path):
        """Own the launch lock or forward this launch to its current owner."""
        deadline = monotonic() + 8
        while True:
            # On Windows, a pipe name alone does not exclude a second listener.
            if self.lock.tryLock(0):
                QLocalServer.removeServer(self.channel)
                if not self.server.listen(self.channel):
                    self.lock.unlock()
                    raise OSError(self.server.errorString())
                return True
            if self.lock.error() != QLockFile.LockError.LockFailedError:
                raise OSError(f"Cannot acquire the ChemView launch lock ({self.lock.error().name}).")
            client = QLocalSocket()
            client.connectToServer(self.channel)
            if client.waitForConnected(200):
                self.forward(client, path, deadline)
                return False
            if monotonic() >= deadline:
                raise OSError("The existing ChemView window did not respond.")
            sleep(0.06)

    def forward(self, client, path, deadline):
        if sys.platform == "win32" and (owner := self.lock.getLockInfo()):
            # A foreground launch can grant the existing process permission to activate its window.
            ctypes.windll.user32.AllowSetForegroundWindow(owner[0])
        data = (json.dumps(path) + "\n").encode("ascii")
        if len(data) > self.MAX_REQUEST or client.write(data) != len(data):
            raise OSError("Could not send the launch request to ChemView.")
        client.flush()
        while not client.canReadLine():
            remaining = int((deadline - monotonic()) * 1000)
            if remaining <= 0 or not client.waitForReadyRead(remaining):
                if not client.canReadLine():
                    raise OSError("The existing ChemView window did not acknowledge the launch.")
        if bytes(client.readLine()) != b"ok\n":
            raise OSError("The existing ChemView window rejected the launch request.")

    def accept_connections(self):
        while self.server.hasPendingConnections():
            client = self.server.nextPendingConnection()
            client.setReadBufferSize(self.MAX_REQUEST)
            client.disconnected.connect(client.deleteLater)
            client.readyRead.connect(lambda socket=client: self.read_request(socket))
            QTimer.singleShot(8000, client, client.abort)
            self.read_request(client)

    def read_request(self, client):
        if not client.canReadLine():
            if client.bytesAvailable() >= self.MAX_REQUEST:
                client.abort()
            return
        try:
            path = json.loads(bytes(client.readLine()))
        except (UnicodeError, ValueError, RecursionError):
            client.abort()
            return
        if not isinstance(path, str) or "\0" in path or (path and not os.path.isabs(path)):
            client.abort()
            return
        client.write(b"ok\n")
        client.disconnectFromServer()
        self.open_requested.emit(path)

    def close(self):
        self.server.close()
        self.lock.unlock()
