"""Data-only local and public GitHub ligand sources. Never extract ZIP members."""
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from urllib.parse import quote, unquote, urlsplit
from urllib.request import Request, HTTPRedirectHandler, build_opener
from urllib.error import HTTPError
from zipfile import ZipFile, BadZipFile
import io
import json
import re

from chemview_library_import import STRUCTURE_SUFFIXES, decode_structure
from chemview_tasks import tr

DATABASES = (".sqlite", ".sqlite3", ".db")
FORMATS = STRUCTURE_SUFFIXES + (".pdb", ".com", ".smi", ".smiles", ".csv", ".tsv", ".txt")
LIMIT = 128 * 1024**2
MAX_TOTAL = 2048 * 1024**2
MAX_FILES = 100000
HOSTS = ("api.github.com", "raw.githubusercontent.com")


def data_file(name, direct=False):
    path = PurePosixPath(name)
    if path.suffix.lower() == ".txt" and not direct:
        return bool(re.search(r"smiles|ligands?|uncond_(?:mono|bi)|配体", path.stem, re.I))
    return path.suffix.lower() in FORMATS


@dataclass(frozen=True)
class Candidate:
    name: str
    location: str
    size: int
    online: bool = False

    @property
    def suffix(self):
        return PurePosixPath(self.name).suffix.lower()

    @property
    def folder(self):
        return self.name.split("/", 1)[0] if "/" in self.name else ""

    @property
    def group(self):
        return self.folder, self.suffix


def check(stop):
    if stop and stop.is_set():
        raise InterruptedError(tr("已取消，没有写入。", "Cancelled. No changes saved."))


def local_files(paths, target, stop=None):
    found = []
    seen = set()
    for raw in paths:
        root = Path(raw)
        if not root.exists():
            raise FileNotFoundError(str(root))
        for path in (root.rglob("*") if root.is_dir() else [root]):
            check(stop)
            if not data_file(path.name, path==root) and path.suffix.lower() not in DATABASES + (".zip",):
                continue
            if path.is_symlink() or not path.is_file():
                continue
            base = root if root.is_dir() else root.parent
            name = path.relative_to(base)
            if any(part.startswith(".") or part == "__MACOSX" for part in name.parts):
                continue
            real = path.resolve()
            if not real.is_relative_to(base.resolve()) or real in seen or real == target.resolve():
                continue
            seen.add(real)
            found.append(Candidate(name.as_posix(), str(real), path.stat().st_size))
            if len(found) > MAX_FILES:
                raise ValueError(tr("文件过多，请分目录导入。","Too many files. Import smaller folders."))
    return sorted(found, key=lambda f:f.name.casefold())


class PublicOnly(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        target = urlsplit(newurl)
        if target.scheme != "https" or target.netloc not in HOSTS:
            raise ValueError(tr("拒绝非 GitHub 地址的跳转。","Redirect outside GitHub refused."))
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def download(url, stop=None, limit=LIMIT):
    u = urlsplit(url)
    if u.scheme != "https" or u.netloc not in HOSTS:
        raise ValueError("Invalid GitHub URL")
    check(stop)
    req = Request(url, headers={"User-Agent": "ChemView-Ligand-Importer", "Accept-Encoding":"identity"})
    try:
        with build_opener(PublicOnly()).open(req, timeout=22) as response:
            buf = bytearray()
            while True:
                check(stop)
                block = response.read(256*1024)
                if not block:
                    return bytes(buf)
                buf.extend(block)
                if len(buf) > limit:
                    raise ValueError(tr("下载过大，请选择较小的文件。","Download too large. Select a smaller file."))
    except HTTPError as exc:
        if exc.code in (403, 429):
            raise ValueError(tr("GitHub 访问受限。请稍后重试，或选择已下载的 ZIP。",
                                "GitHub rate limit or access denied. Retry later or select a local ZIP.")) from exc
        raise


def github_files(link, stop=None):
    """Resolve a branch once. Only regular files below the selected prefix can be imported."""
    link = link.strip()
    if re.fullmatch(r"[\w.-]+/[\w.-]+", link):
        link = "https://github.com/" + link
    u = urlsplit(link)
    raw = u.netloc == "raw.githubusercontent.com"
    parts = unquote(u.path).strip("/").split("/")
    if (u.scheme != "https" or u.netloc not in ("github.com", "www.github.com", "raw.githubusercontent.com")
            or len(parts) < 2 or any(p in ("", ".", "..") or "\\" in p for p in parts)
            or not all(re.fullmatch(r"[\w.-]+", p) for p in parts[:2])):
        raise ValueError(tr("请输入公开 GitHub 仓库、目录或文件的 HTTPS 地址。", "Use a public GitHub repository, folder or file HTTPS URL."))
    owner, repo = parts[0], parts[1].removesuffix(".git")
    tail = parts[2:]
    kind = "blob" if raw else tail.pop(0) if tail else ""
    if kind == "archive" and tail and tail[-1].endswith(".zip"):
        tail[-1] = tail[-1][:-4]
        kind = "tree"
    if tail[:2] in (["refs","heads"], ["refs","tags"]):
        tail = tail[2:]
    if kind not in ("", "tree", "blob") or (kind and not tail):
        raise ValueError(tr("请使用仓库、tree 或 blob 链接。","Use a repository, tree or blob URL."))
    api = f"https://api.github.com/repos/{owner}/{repo}/git/trees/"
    # A ref may contain slashes. Do not silently scan a broader directory on a miss.
    for n in range(1, min(6, len(tail) or 1)+1):
        ref = "/".join(tail[:n]) if tail else "HEAD"
        prefix = "/".join(tail[n:])
        try:
            tree = json.loads(download(api+quote(ref,safe="")+"?recursive=1", stop, 32*1024**2))
        except HTTPError as exc:
            if exc.code == 404:
                continue
            raise
        if tree.get("truncated"):
            raise ValueError(tr("GitHub 文件列表不完整，请下载后从本地导入。","GitHub truncated this tree. Download it and import locally."))
        sha = tree["sha"]
        if not re.fullmatch(r"[a-f0-9]{40,64}",sha):
            raise ValueError("Invalid GitHub revision")
        result = []
        exists = not prefix and kind != "blob"
        for entry in tree["tree"]:
            check(stop)
            path = entry["path"]
            if kind == "blob" and path != prefix:
                continue
            if kind != "blob" and prefix and not path.startswith(prefix+"/"):
                continue
            exists = True
            if entry.get("mode") not in ("100644","100755") or entry["type"] != "blob":
                continue
            name = path.split("/")[-1] if kind == "blob" else path[len(prefix)+1:] if prefix else path
            if any(p.startswith(".") or not p for p in name.split("/")) or "\\" in name:
                continue
            if data_file(name, kind=="blob") or name.lower().endswith(".zip"):
                url = f"https://raw.githubusercontent.com/{owner}/{repo}/{sha}/{quote(path)}"
                result.append(Candidate(name,url,entry.get("size",0),True))
        if exists:
            return (PurePosixPath(prefix).stem if prefix else repo), result
    raise ValueError(tr("未找到公开仓库、分支或路径。私有库可下载后在本地导入。",
                        "Public repository, branch or path not found. Import private libraries locally."))


def documents(item, stop=None):
    check(stop)
    if item.online:
        raw = download(item.location, stop)
        if raw.startswith(b"version https://git-lfs.github.com/spec/"):
            raise ValueError(tr("Git LFS 指针，请先下载原文件。","Git LFS pointer. Download the original file first."))
    if item.suffix != ".zip":
        if item.size > LIMIT:
            raise ValueError("File exceeds 128 MiB")
        yield item.name, item.location, decode_structure(raw if item.online else Path(item.location).read_bytes())
        return
    with ZipFile(io.BytesIO(raw) if item.online else item.location) as archive:
        count = size = 0
        for entry in archive.infolist():
            check(stop)
            path = PurePosixPath(entry.filename.replace("\\","/"))
            if (entry.is_dir() or path.is_absolute() or any(p.startswith(".") or p=="__MACOSX" for p in path.parts)
                    or not data_file(str(path))):
                continue
            size += entry.file_size
            count += 1
            if count > MAX_FILES or size > MAX_TOTAL or entry.file_size > LIMIT:
                raise ValueError(tr("ZIP 内容过大，请拆分。","ZIP contents exceed limits. Split the archive."))
            yield str(path), item.location+"!/"+str(path), decode_structure(archive.read(entry))
        if not count:
            raise BadZipFile(tr("ZIP 内未找到支持的结构文件。","No supported structures in ZIP."))
