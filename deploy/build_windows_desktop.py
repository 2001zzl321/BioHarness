"""Build the BioHarness Windows x64 folder and an optional deterministic ZIP."""

from __future__ import annotations

import argparse
import base64
from hashlib import file_digest
from importlib import metadata
import json
from pathlib import Path
import re
import shutil
import stat
import zipfile

from packaging.requirements import Requirement
from packaging.utils import canonicalize_name


PROJECT = Path(__file__).resolve().parents[1]
WORK = PROJECT.parent
CELLWORKBENCH = WORK.parent / "outputs" / "CellWorkbench_v0.11"
WEB_ENV = WORK / "bio_harness_venv"
NATIVE = PROJECT / "desktop" / "build"
WEB_ROOTS = ("fastapi", "uvicorn", "python-multipart", "mcp", "pypdf")
NATIVE_FILES = ("BioHarness.exe", "Microsoft.Web.WebView2.Core.dll",
                "Microsoft.Web.WebView2.WinForms.dll", "WebView2Loader.dll")
ANALYSIS_FILES = ("runner.py", "parent_lineage.py", "qc_preview.py", "lineage.py",
                  "manual_annotation.py", "reference_agent.py", "cellmarker_reference.py",
                  "geo_context.py", "chat_api.py", "tool_api.py")
CELLMARKER_PROVENANCE = Path("data/cellmarker/provenance.json")
CELLMARKER_INDEX = CELLMARKER_PROVENANCE.with_name("cellmarker3_human_v1.sqlite3")
CELLMARKER_SHA256 = "ca6f75f429b330cee2376faa7b917335e6bd68135855631daecc2417933a838e"
PIPELINE_FILES = ("run.py", "report.py", "multisample.py", "config_pbmc.json",
                  "grn_backend.py", "requirements.txt", "requirements-grn.txt", "README.md")
DEMO_FILES = ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")
WEBVIEW2 = "https://learn.microsoft.com/microsoft-edge/webview2/concepts/distribution"
WEBVIEW2_DOWNLOAD = "https://developer.microsoft.com/microsoft-edge/webview2/#download"


def digest(path: Path, algorithm="sha256"):
    with path.open("rb") as stream:
        return file_digest(stream, algorithm)


def write_json(path: Path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, sort_keys=True, indent=2) + "\n", encoding="utf-8")


def public_file(source: Path, destination: Path, *, source_root: Path):
    if not source.is_file() or not source.resolve().is_relative_to(source_root.resolve()) or source.is_symlink():
        raise ValueError(f"Expected a regular file in the declared package source: {source.name}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, destination)


def ordinary(path: Path):
    if path == CELLMARKER_INDEX:
        return True
    # delvewheel stores required Windows DLLs under directories such as sklearn/.libs.
    return (not any((part.startswith(".") and part != ".libs") or part in {"__pycache__", "node_modules"}
                    for part in path.parts)
            and path.suffix.lower() not in {".pyc", ".pyo", ".nbc", ".nbi", ".sqlite", ".sqlite3", ".db"})


def files_in(folder: Path):
    if not folder.is_dir():
        raise FileNotFoundError(f"Package component is missing: {folder.name}")
    paths = [path for path in folder.rglob("*") if path.is_file()]
    return sorted(paths, key=lambda path: path.relative_to(folder).as_posix())


def copy_tree(source: Path, destination: Path, *, include=lambda path: True):
    for path in files_in(source):
        relative = path.relative_to(source)
        if ordinary(relative) and include(relative):
            public_file(path, destination / relative, source_root=source)


def pinned_versions(lock: Path):
    result = {}
    for line in lock.read_text(encoding="utf-8-sig").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        match = re.fullmatch(r"([A-Za-z0-9_.-]+)==([^\s;]+)", line)
        if not match:
            raise ValueError(f"Web build needs an exact dependency pin: {line}")
        name = canonicalize_name(match[1])
        if name in result:
            raise ValueError(f"Duplicate web version pin: {name}")
        result[name] = match[2]
    return result


def web_distributions(web_env: Path, lock: Path):
    site = web_env / "Lib" / "site-packages"
    registered = {canonicalize_name(dist.metadata["Name"]): dist for dist in metadata.distributions(path=[str(site)])}
    locked = pinned_versions(lock)
    selected = {}
    seen_extras = {}
    requirements = [Requirement(name) for name in WEB_ROOTS]
    target = {"implementation_name": "cpython", "implementation_version": "3.12.10", "os_name": "nt",
              "platform_machine": "AMD64", "platform_python_implementation": "CPython", "platform_system": "Windows",
              "python_full_version": "3.12.10", "python_version": "3.12", "sys_platform": "win32", "extra": ""}
    while requirements:
        requirement = requirements.pop()
        key = canonicalize_name(requirement.name)
        if requirement.url:
            raise ValueError(f"Web dependencies must be pinned local wheel distributions: {requirement}")
        dist = registered.get(key)
        if dist is None or locked.get(key) != dist.version or not requirement.specifier.contains(dist.version, prereleases=True):
            raise ValueError(f"Frozen Windows web dependency missing or mismatched: {key}")
        selected[key] = dist
        prior = seen_extras.setdefault(key, set())
        new_extras = {"", *requirement.extras} - prior
        if not new_extras:
            continue
        prior.update(new_extras)
        for item in dist.requires or ():
            dependency = Requirement(item)
            if dependency.marker is None or any(dependency.marker.evaluate({**target, "extra": extra}) for extra in new_extras):
                requirements.append(dependency)
    return site, dict(sorted(selected.items()))


def overlay(web_env: Path, lock: Path, dest: Path):
    site, distributions = web_distributions(web_env, lock)
    result = {}
    claimed = {}
    for name, dist in distributions.items():
        records = {}
        licenses = []
        for entry in sorted(dist.files or (), key=lambda item: item.as_posix()):
            relative = Path(entry)
            if (relative.is_absolute() or ".." in relative.parts or not ordinary(relative)
                    or relative.suffix.lower() == ".pth" or relative.name.lower() == "direct_url.json"):
                continue
            source = site / relative
            if not source.is_file():
                raise FileNotFoundError(f"Missing wheel file in {name}: {relative.as_posix()}")
            wheel_hash = entry.hash
            if wheel_hash is not None:
                binary = digest(source, wheel_hash.mode).digest()
                recorded = base64.urlsafe_b64encode(binary).decode("ascii").rstrip("=")
                if recorded != wheel_hash.value:
                    raise ValueError(f"Installed wheel has changed: {name}/{relative.as_posix()}")
            output = relative.as_posix()
            sha = digest(source).hexdigest()
            prior = claimed.get(output.casefold())
            if prior is not None and prior != sha:
                raise ValueError(f"Overlay file collision: {output}")
            claimed[output.casefold()] = sha
            public_file(source, dest / relative, source_root=site)
            records[output] = sha
            if any("licens" in part.casefold() or "copying" in part.casefold() or "notice" in part.casefold()
                   for part in relative.parts):
                licenses.append(output)
        if not records:
            raise ValueError(f"Wheel contents missing from RECORD: {name}")
        result[name] = {"version": dist.version, "files": records, "license_files": licenses,
                        "license_expression": dist.metadata.get("License-Expression") or dist.metadata.get("License")}
    return result


def install_backend(project: Path, stage: Path):
    bio = stage / "bio"
    source = project / "backend"
    copy_tree(source, bio / "backend", include=lambda path: path.suffix.lower() in {".py",".r"})
    for name in ("methods", "cell_tools"):
        copy_tree(project / "config" / name, bio / "config" / name)
    # Install web-only dependencies before backend imports. Analysis uses the unmodified science search path.
    init = bio / "backend" / "__init__.py"
    public_file(source / "__init__.py", stage / "source" / "backend_original_init.py", source_root=source)
    with init.open("a", encoding="utf-8") as handle:
        handle.write("\nfrom ._portable_web_deps import activate as _activate\n_activate()\ndel _activate\n")
    (bio / "backend" / "_portable_web_deps.py").write_text(
        '"""Activate only the verified web dependency overlay in web/MCP processes."""\n'
        'import os\n'
        'from pathlib import Path\n'
        'import sys\n\n'
        '_dll_handles = []\n\n'
        'def activate():\n'
        '    web = Path(__file__).resolve().parents[2] / "runtime" / "web-packages"\n'
        '    paths = [web, web / "win32", web / "win32" / "lib", web / "Pythonwin"]\n'
        '    sys.path[:0] = [str(path) for path in paths if path.is_dir() and str(path) not in sys.path]\n'
        '    native = web / "pywin32_system32"\n'
        '    if native.is_dir():\n'
        '        _dll_handles.append(os.add_dll_directory(str(native)))\n',
        encoding="utf-8",
    )
    copy_tree(project / "frontend" / "dist", bio / "frontend" / "dist")
    copy_tree(project / "frontend" / "src", stage / "source" / "frontend" / "src")
    for name in ("index.html", "package.json", "package-lock.json", "vite.config.js"):
        public_file(project / "frontend" / name, stage / "source" / "frontend" / name, source_root=project)
    copy_tree(project / "skills", bio / "skills", include=lambda path: path.suffix.lower() == ".md")
    demo = project / "examples" / "pbmc3k_mex"
    for name in DEMO_FILES:
        public_file(demo / name, bio / "examples" / "pbmc3k_mex" / name, source_root=demo)


def install_science(source: Path, stage: Path):
    runtime = stage / "runtime"
    copy_tree(source / "runtime", runtime)
    extra = WORK / "addons17"
    installed = {canonicalize_name(d.metadata["Name"]): d.version for d in metadata.distributions(path=[str(extra)])}
    expected = pinned_versions(PROJECT / "science-addons.lock")
    if installed != expected:
        raise ValueError("Missing or changed scientific dependencies")
    copy_tree(extra, runtime / "science-addons", include=lambda p:p.name!="direct_url.json" and p.suffix!=".pth")
    public_file(PROJECT/"science-addons.lock", stage/"science-addons.lock", source_root=PROJECT)
    python = runtime / "python.exe"
    if not python.is_file() or not (runtime / "python312.dll").is_file():
        raise ValueError("Expected the verified Cell Workbench Python 3.12 x64 embedded runtime.")
    path_config = runtime / "python312._pth"
    path_config.write_text("python312.zip\n.\nsite-packages\nscience-addons\n..\\bio\n..\\analysis\n", encoding="ascii")
    app = source / "app"
    for name in ANALYSIS_FILES:
        public_file(app / name, stage / "analysis" / name, source_root=app)
    for name in PIPELINE_FILES:
        public_file(app / "scrna_mvp" / name, stage / "analysis" / "scrna_mvp" / name, source_root=app)
    copy_tree(source / "licenses", stage / "licenses" / "CellWorkbench")
    public_file(source / "第三方组件.txt", stage / "licenses" / "CellWorkbench-components.txt", source_root=source)
    public_file(source / "provenance.json", stage / "source" / "CellWorkbench-v0.11-provenance.json", source_root=source)
    index_metadata = json.loads((source / CELLMARKER_PROVENANCE).read_text(encoding="utf-8-sig"))
    if (index_metadata.get("index_sha256") != CELLMARKER_SHA256 or
            digest(source / CELLMARKER_INDEX).hexdigest() != CELLMARKER_SHA256):
        raise ValueError("The public CellMarker index differs from the pinned release.")
    for relative in (CELLMARKER_INDEX, CELLMARKER_PROVENANCE):
        public_file(source / relative, stage / relative, source_root=source)
    data = source / "data"
    public_file(data / "provenance.json", stage / "bio" / "examples" / "PBMC3k-provenance.json", source_root=data)
    for name in DEMO_FILES:
        demo = stage / "bio" / "examples" / "pbmc3k_mex" / name
        if digest(data / "pbmc3k_mex" / name).digest() != digest(demo).digest():
            raise ValueError(f"Public PBMC fixture differs from the verified upstream sample: {name}")


def install_native(native: Path, stage: Path):
    for name in NATIVE_FILES:
        public_file(native / name, stage / name, source_root=native)
    for path in sorted(native.iterdir()):
        if path.is_file() and path.suffix.lower() in {".txt", ".md", ".json"} and any(
            token in path.name.casefold() for token in ("license", "notice", "version", "provenance")
        ):
            public_file(path, stage / "licenses" / "WebView2" / path.name, source_root=native)
    for folder in (native.parent, native):
        for path in sorted(folder.iterdir()):
            if path.is_file() and path.suffix.lower() in {".cs", ".csproj", ".ps1", ".manifest"}:
                public_file(path, stage / "source" / "desktop" / path.name, source_root=folder)


def documents(project: Path, stage: Path, *, headless: bool):
    for name in ("LICENSE", "NOTICE", "README.md", "requirements.lock"):
        public_file(project / name, stage / name, source_root=project)
    copy_tree(project / "docs", stage / "docs", include=lambda path: path.suffix.lower() in {".md", ".png", ".jpg"})
    desktop_docs = project / "docs" / "Windows桌面版.md"
    if desktop_docs.is_file():
        public_file(desktop_docs, stage / desktop_docs.name, source_root=project)
    public_file(Path(__file__).resolve(), stage / "source" / Path(__file__).name, source_root=project)
    public_file(Path(__file__).with_name("smoke_windows_desktop.py"), stage / "source" / "smoke_windows_desktop.py",
                source_root=project)
    (stage / "开始使用.md").write_text(
        "# BioHarness Windows 便携版 v0.1.10\n\n"
        "多样本差异、注释冲突和连续计划详见 docs/供体差异与连续计划.md。voom + limma 使用本机 R，另有随包探索检验。在任务主页查看母群与亚簇，可从同一版本选两个亚簇比较差异与功能。详见 docs/亚簇分析.md。可从选群分析进入通讯统计和多样本比较。从左栏打开方法与文献或多组学分析。详见 Windows桌面版.md。\n\n"
        + ("此目录用于后端试验，包含本机计算环境。\n" if headless
           else "完整解压后双击 BioHarness.exe。分析和审查工作区在桌面窗口中打开。\n")
        + "基础 Python、LIANA+ 和 Muon 随包提供。CellChat、Seurat、MSstats 需要本机 R 环境，totalVI、Squidpy 需要独立 Python 环境。公开 PBMC3k 示例可以在本机运行。"
          "可一次选择包含多个 10x H5 或 MEX 三件套的总目录，核对样本名和预检后联合聚类。详见 docs/联合聚类.md。10x Multiome H5 的 RNA 部分可直接用于粗聚类。"
          "聚类完成后，可以在对话中输入“按外周血参考做初步注释，再准备手工精细注释”，点击返回的簇进入复核。\n\n"
          "单群拟时序可以只选择 A。对话中输入多步需求可预览任务计划，详见 docs/任务规划.md。在已完成聚类的任务中输入“比较簇 0 和簇 1 的功能，FDR 0.05”，或打开选群分析。确认后在本机计算。"
          "结果记录可切换图表、调整参数，或在预览汇总后选择模型复核。方法及边界见 docs/选群分析.md。\n\n"
          "首次注释会从随包快照建立共享知识库，位于任务工作目录下的 knowledge 文件夹。"
          "设置 BIOHARNESS_RAG_DIR 可以指定独立的知识库根目录。运行时按组织、疾病和实测 marker 检索记录。\n\n"
          "桌面显示依赖 Microsoft Edge WebView2 Evergreen Runtime。Windows 11 内置该组件，"
          "符合条件的 Windows 10 设备通常已安装。缺少组件时可安装微软官方的 x64 Evergreen Runtime。 "
        + f"[微软说明]({WEBVIEW2}) · [官方安装包]({WEBVIEW2_DOWNLOAD})\n\n"
          "默认任务数据保存在 Windows 本地应用数据目录的 BioHarnessStudio 文件夹内。"
          "右侧可预览当前结果、UMAP、质控和阶段证据。可在任务对话中查图、质控、标记基因和参数。"
          "任务可从左侧删除；当多个任务引用同一上传副本时，该副本由仍引用它的任务保留。\n\n"
          "原项目说明保存在 README.md，架构对照见 docs/architecture.md。"
          "第三方组件的版本与文件摘要见 provenance.json 和文件清单。\n",
        encoding="utf-8",
    )


def manifest(stage: Path):
    data = {}
    for path in files_in(stage):
        relative = path.relative_to(stage)
        if relative.as_posix() != "FILES.sha256" and ordinary(relative):
            data[relative.as_posix()] = digest(path).hexdigest()
    (stage / "FILES.sha256").write_text("".join(f"{hash_}  {name}\n" for name, hash_ in data.items()),
                                       encoding="utf-8")
    return data


def package(project: Path, cellworkbench: Path, web_env: Path, native: Path,
            stage: Path, *, headless=False):
    if stage.exists():
        raise FileExistsError(f"Choose a new staging directory: {stage}")
    if not headless and not all((native / name).is_file() for name in NATIVE_FILES):
        raise FileNotFoundError("Native build is incomplete. Build WebView2 host first, or stage a headless test.")
    stage.mkdir(parents=True)
    install_backend(project, stage)
    install_science(cellworkbench, stage)
    web = overlay(web_env, project / "requirements.lock", stage / "runtime" / "web-packages")
    if not headless:
        install_native(native, stage)
    documents(project, stage, headless=headless)
    provenance = {
        "platform": "Windows x64", "desktop": not headless, "python": "3.12.10", "release_version": "0.1.10",
        "upstream_analysis": "CellWorkbench v0.11",
        "upstream_manifest_sha256": digest(cellworkbench / "provenance.json").hexdigest(),
        "presales_reference": "ac94134163fafa698ca35c9eab72b05556ff0070",
        "web_dependency_roots": list(WEB_ROOTS), "web_dependencies": web,
        "web_lock_sha256": digest(project / "requirements.lock").hexdigest(),
        "webview2": {"mode": "Evergreen", "distribution": WEBVIEW2} if not headless else None,
        "release_file_hashes": "FILES.sha256",
        "science_provenance": "source/CellWorkbench-v0.11-provenance.json",
        "cellmarker_provenance": CELLMARKER_PROVENANCE.as_posix(),
        "public_example": {name: digest(stage / "bio" / "examples" / "pbmc3k_mex" / name).hexdigest()
                           for name in DEMO_FILES},
    }
    write_json(stage / "provenance.json", provenance)
    hashes = manifest(stage)
    return {"files": len(hashes), "web_packages": len(web), "desktop": not headless}


def write_zip(stage: Path, path: Path):
    if path.exists() or path.is_relative_to(stage):
        raise ValueError("Choose a new ZIP destination outside the staging folder.")
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(f".{path.name}.tmp")
    try:
        with zipfile.ZipFile(partial, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=5) as archive:
            for source in files_in(stage):
                package_path = source.relative_to(stage)
                if not ordinary(package_path):
                    continue
                relative = (Path("BioHarness") / package_path).as_posix()
                info = zipfile.ZipInfo(relative, date_time=(2024, 1, 1, 0, 0, 0))
                info.compress_type = zipfile.ZIP_DEFLATED
                info.external_attr = (stat.S_IFREG | 0o644) << 16
                with source.open("rb") as raw, archive.open(info, "w", force_zip64=True) as out:
                    shutil.copyfileobj(raw, out, length=1024 * 1024)
        partial.rename(path)
    except Exception:
        partial.unlink(missing_ok=True)
        raise
    checksum = digest(path).hexdigest()
    path.with_suffix(path.suffix + ".sha256").write_text(f"{checksum}  {path.name}\n", encoding="utf-8")
    return checksum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=PROJECT)
    parser.add_argument("--cellworkbench", type=Path, default=CELLWORKBENCH)
    parser.add_argument("--web-env", type=Path, default=WEB_ENV)
    parser.add_argument("--native-dir", type=Path, default=NATIVE)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--zip", type=Path)
    parser.add_argument("--headless", action="store_true")
    args = parser.parse_args()
    stage = args.stage.resolve()
    result = package(args.project.resolve(), args.cellworkbench.resolve(), args.web_env.resolve(),
                     args.native_dir.resolve(), stage, headless=args.headless)
    if args.zip:
        result["zip_sha256"] = write_zip(stage, args.zip.resolve())
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
