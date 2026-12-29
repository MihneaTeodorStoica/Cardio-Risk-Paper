# SPDX-License-Identifier: MIT
"""Render the canonical Markdown and verified result fragments with Pandoc citeproc."""
from __future__ import annotations

import argparse
import gzip
import hashlib
from importlib.metadata import distribution, version
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
from tempfile import TemporaryDirectory
import unicodedata
from urllib.parse import unquote, urlsplit


DIRECTIVE = re.compile(
    r"^[ \t]*<!--[ \t]*result:[ \t]*(?:([A-Za-z0-9][\w.-]*)/)?([A-Za-z0-9][\w.-]*\.md)[ \t]*-->[ \t]*$",
    re.M | re.ASCII,
)
RESULT_COMMENT = re.compile(r"<!--\s*result\s*:")
REPORT_ROOT = Path("tables")
REPORT_NAMESPACES = {"clinical-v2", "clinical-v3", "public-synthetic", "audit-v1", "audit-development"}
DEFAULT_OUTPUTS = {
    "typst": "manuscript.pdf",
    "arxiv": "manuscript_arXiv.pdf",
    "docx": "manuscript.docx",
}
FIGURE_FORMATS = {
    "typst": {".svg", ".png", ".jpg", ".jpeg", ".gif"},
    "arxiv": {".pdf", ".png", ".jpg", ".jpeg"},
    "docx": {".png"},
}
FIGURE_VARIANTS = {
    "typst": {".pdf": ".svg"},
    "arxiv": {".svg": ".pdf"},
    "docx": dict.fromkeys({".svg", ".pdf", ".jpg", ".jpeg", ".gif"}, ".png"),
}
PANDOC_ARGS = (
    "--standalone", "--citeproc", "--number-sections", "--fail-if-warnings",
    "--metadata=reference-section-title:References",
    "--variable=fontsize:10pt", "--variable=papersize:a4",
)
ASCII_NOTATION = str.maketrans({
    "‘": "'", "’": "'", "“": '"', "”": '"', "–": "-", "—": "-", "−": "-",
    "‑": "-", "…": "...", "≤": "<=", "≥": ">=", "±": "+/-", "×": "x", "→": "->",
    "²": "^2", "³": "^3", "µ": "micro", "μ": "micro",
})


def _sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _within(root: Path, relative: str | Path) -> Path:
    path = (root / relative).resolve()
    if not path.is_relative_to(root):
        raise ValueError(f"Manuscript resource must stay inside {root}: {relative}")
    return path


def _report(source: Path, namespace: str, hashes: dict[str, str]) -> dict:
    if namespace not in REPORT_NAMESPACES:
        raise ValueError(f"Unknown result namespace: {namespace}")
    directory = REPORT_ROOT / namespace
    folder = _within(source, directory)
    filename = "table_manifest.json"
    index = _within(folder, filename)
    if not index.is_file():
        raise FileNotFoundError(f"Missing report receipt: {index}")
    receipt = index.read_bytes()
    hashes[(directory / filename).as_posix()] = hashlib.sha256(receipt).hexdigest()
    report = json.loads(receipt)
    if namespace == "audit-development":
        for key, digest in report["source_files_sha256"].items():
            if _sha256(_within(source.parent, key)) != digest:
                raise ValueError(f"Development figure source changed: {key}")
        for key, digest in report["aggregate_files_sha256"].items():
            if _sha256(_within(folder, key)) != digest:
                raise ValueError(f"Development figure data changed: {key}")
    return report


def _figure_receipts(namespace: str, report: dict) -> dict[str, str]:
    directory = REPORT_ROOT / namespace
    figures = {}
    for key, digest in report.get("figures", {}).items():
        path = Path(key)
        # Original v2 receipts used filenames instead of manuscript-relative keys.
        if namespace == "clinical-v2" and len(path.parts) == 1:
            path = directory / path
        if not path.is_relative_to(directory) or path == directory or ".." in path.parts or "\\" in key:
            raise ValueError(f"Figure receipt is outside its result namespace: {namespace}/{key}")
        relative = path.as_posix()
        if relative in figures:
            raise ValueError(f"Duplicate figure receipt: {relative}")
        figures[relative] = digest
    return figures


def _expand(manuscript: Path) -> tuple[str, dict[str, str], dict[str, str]]:
    source = manuscript.read_bytes()
    text = source.decode("utf-8").replace("\r\n", "\n")
    hashes = {manuscript.name: hashlib.sha256(source).hexdigest()}
    if not RESULT_COMMENT.search(text):
        return text, hashes, {}
    manifests = {}
    seen = set()
    source_dir = manuscript.parent.resolve()

    def replace(match: re.Match[str]) -> str:
        namespace, name = match.groups()
        namespace = namespace or "clinical-v2"
        if namespace not in manifests:
            manifests[namespace] = _report(source_dir, namespace, hashes)
        directory = REPORT_ROOT / namespace
        known = manifests[namespace]["fragments"]
        key = (namespace, name)
        if name not in known:
            raise ValueError(f"Unknown result fragment: {name}")
        if key in seen:
            raise ValueError(f"Duplicate result fragment: {namespace}/{name}")
        seen.add(key)
        path = _within(_within(source_dir, directory), name)
        if not path.is_file():
            raise FileNotFoundError(f"Missing result fragment: {path}")
        fragment = path.read_bytes()
        digest = hashlib.sha256(fragment).hexdigest()
        if digest != known[name]:
            raise ValueError(f"Result fragment differs from its report receipt: {name}")
        hashes[(directory / name).as_posix()] = digest
        content = fragment.decode("utf-8").rstrip()
        # A directive between contiguous text lines continues that paragraph.
        start, end = match.span()
        if start > 1 and text[start - 2] != "\n" and text[end + 1:end + 2] not in ("", "\n"):
            return content
        return "\n" + content + "\n"

    expanded = DIRECTIVE.sub(replace, text)
    if RESULT_COMMENT.search(expanded):
        raise ValueError("Malformed or nested result directive; use <!-- result: filename.md --> on its own line")
    figures = {
        key: digest
        for namespace, receipt in manifests.items()
        for key, digest in _figure_receipts(namespace, receipt).items()
    }
    return expanded, hashes, figures


def _images(node):
    if isinstance(node, dict):
        if node.get("t") == "Image":
            yield node["c"][2]
        for value in node.values():
            yield from _images(value)
    elif isinstance(node, list):
        for value in node:
            yield from _images(value)


def _stage_figures(document, source: Path, stage: Path, folder: Path, *, format: str,
                   hashes: dict[str, str], report_figures: dict[str, str]) -> list[Path]:
    staged = {}
    for target in _images(document):
        url = urlsplit(target[0])
        decoded = unquote(url.path)
        original = Path(decoded)
        if (url.scheme or url.netloc or url.query or url.fragment or original.is_absolute()
                or ".." in original.parts or "\\" in decoded):
            raise ValueError(f"Expected a local relative figure, not {target[0]}")
        if (len(original.parts) < 3 or original.parts[0] != REPORT_ROOT.name
                or original.parts[1] not in REPORT_NAMESPACES):
            raise ValueError(f"Figure must be in a result namespace: {original}")
        namespace = original.parts[1]
        directory = REPORT_ROOT / namespace
        if (directory / "table_manifest.json").as_posix() not in hashes:
            receipt = _report(source, namespace, hashes)
            report_figures.update(_figure_receipts(namespace, receipt))

        variant = FIGURE_VARIANTS[format].get(original.suffix.lower())
        selected = original.with_suffix(variant) if variant else original
        if selected.suffix.lower() not in FIGURE_FORMATS[format]:
            raise ValueError(f"Unsupported {format} figure: {original}")
        for candidate in (original, selected) if variant else (original,):
            path = _within(source, candidate)
            key = candidate.as_posix()
            digest = hashes.get(key)
            if digest is None:
                if not path.is_file():
                    raise FileNotFoundError(f"Missing figure: {path}")
                digest = _sha256(path)
            if report_figures.get(key) != digest:
                raise ValueError(f"Figure is not bound to its report receipt: {key}")
            hashes[key] = digest
        if selected not in staged:
            if stage == source and format == "typst":
                staged[selected] = selected
            else:
                stem = re.sub(r"[^A-Za-z0-9._-]+", "-", selected.stem).strip(".-") or "figure"
                suffix = selected.suffix.lower()
                name = folder / (stem + suffix)
                sequence = 2
                while name in staged.values():
                    name = folder / f"{stem}-{sequence}{suffix}"
                    sequence += 1
                (stage / folder).mkdir(exist_ok=True)
                shutil.copyfile(path, stage / name)
                staged[selected] = name
        target[0] = staged[selected].as_posix()
    return list(staged.values())


def _plain(pandoc, document, blocks) -> str:
    return pandoc.convert_text(
        json.dumps({"pandoc-api-version": document["pandoc-api-version"], "meta": {}, "blocks": blocks}),
        to="plain", format="json", extra_args=["--wrap=none"],
    ).strip()


def _meta_text(pandoc, document, value) -> str:
    kind, content = value["t"], value["c"]
    if kind == "MetaInlines":
        return _plain(pandoc, document, [{"t": "Plain", "c": content}])
    if kind == "MetaBlocks":
        return _plain(pandoc, document, content)
    if kind == "MetaList":
        return ", ".join(_meta_text(pandoc, document, item) for item in content)
    if kind == "MetaString":
        return content
    raise ValueError(f"Expected textual title, author or abstract, not {kind}")


def _ascii_field(label: str, value: str) -> str:
    text = unicodedata.normalize("NFKD", value.translate(ASCII_NOTATION))
    text = " ".join("".join(c for c in text if not unicodedata.combining(c)).split())
    if not text or not text.isascii() or "\\" in text or not text.isprintable():
        raise ValueError(f"arXiv {label} needs nonempty ASCII text without TeX macros")
    return text


def _arxiv_metadata(pandoc, document) -> str:
    fields = document["meta"]
    if not {"author", "title"} <= fields.keys():
        raise ValueError("arXiv metadata requires manuscript title and author")
    title, author = (_ascii_field(key, _meta_text(pandoc, document, fields[key])) for key in ("title", "author"))
    blocks = document["blocks"]
    headings = [i for i, block in enumerate(blocks)
                if block["t"] == "Header" and len(block["c"][2]) == 1
                and block["c"][2][0].get("t") == "Str"
                and block["c"][2][0]["c"].casefold() == "abstract"]
    if len(headings) > 1 or (headings and "abstract" in fields):
        raise ValueError("Manuscript has more than one abstract")
    if "abstract" in fields:
        abstract = _meta_text(pandoc, document, fields["abstract"])
    elif headings:
        start = headings[0]
        level = blocks[start]["c"][0]
        end = next((i for i in range(start + 1, len(blocks))
                    if blocks[i]["t"] == "Header" and blocks[i]["c"][0] <= level), len(blocks))
        abstract = _plain(pandoc, document, blocks[start + 1:end])
    else:
        raise ValueError("arXiv metadata requires a manuscript abstract")
    abstract = _ascii_field("abstract", abstract)
    if len(abstract) > 1920:
        raise ValueError(f"arXiv abstract is {len(abstract)} characters; the limit is 1,920")
    return f"Title: {title}\nAuthors: {author}\n\nAbstract:\n{abstract}\n"


def _tex_environment() -> tuple[dict[str, str], str]:
    env = os.environ.copy()
    directory = env.get("TEXLIVE_BIN")
    if directory:
        env["PATH"] = directory + os.pathsep + env.get("PATH", "")
    else:
        local = Path.home() / ".local/share/texlive/2025/bin"
        candidates = sorted(path.parent for path in local.glob("*/pdflatex") if os.access(path, os.X_OK))
        if candidates:
            env["PATH"] = str(candidates[0]) + os.pathsep + env.get("PATH", "")
    for executable in ("pdflatex", "kpsewhich", "latexmk"):
        if not shutil.which(executable, path=env.get("PATH")):
            raise RuntimeError(f"Missing {executable}; set TEXLIVE_BIN to a TeX Live 2025 binary directory")
    engine = subprocess.check_output(["pdflatex", "--version"], env=env, text=True).splitlines()[0]
    if "TeX Live 2025" not in engine:
        raise RuntimeError(f"Expected arXiv-compatible TeX Live 2025; found {engine}")
    package = subprocess.run(["kpsewhich", "savetrees.sty"], env=env, capture_output=True, text=True)
    if package.returncode or not package.stdout.strip():
        raise RuntimeError("Install savetrees in the selected TeX Live 2025 tree")
    return env, engine


def _compile_tex(stage: Path, env: dict[str, str]) -> None:
    build = subprocess.run(
        ["latexmk", "-norc", "-pdf", "-bibtex-", "-interaction=nonstopmode", "-halt-on-error",
         "-latexoption=-no-shell-escape", "manuscript.tex"],
        cwd=stage, env=env, capture_output=True, text=True,
    )
    if build.returncode:
        raise RuntimeError(f"pdfLaTeX compilation failed:\n{build.stdout}\n{build.stderr}")
    log = (stage / "manuscript.log").read_text(encoding="utf-8", errors="replace")
    if re.search(r"(?:LaTeX|Package \S+) Warning: (?:There were undefined|(?:Reference|Citation).*undefined)"
                 r"|Missing character:", log):
        raise RuntimeError("The final TeX log contains unresolved references or missing characters")
    overfull = re.findall(r"Overfull \\[hv]box \(([0-9.]+)pt too (?:wide|high)\)", log)
    if any(float(points) > 5 for points in overfull):
        raise RuntimeError(f"TeX layout is overfull by {max(map(float, overfull)):.2f} pt; split the display")


def _archive(stage: Path, destination: Path, files: list[Path]) -> None:
    with destination.open("wb") as stream, gzip.GzipFile(mode="wb", filename="", fileobj=stream, mtime=0) as compressed, \
            tarfile.open(fileobj=compressed, mode="w") as archive:
        for relative in files:
            path = stage / relative
            item = archive.gettarinfo(path, arcname=relative.as_posix())
            item.uid = item.gid = item.mtime = 0
            item.uname = item.gname = ""
            item.mode = 0o644
            with path.open("rb") as data:
                archive.addfile(item, data)


def _render_arxiv(pandoc, document, source: Path, bibliography: Path, output: Path,
                  hashes: dict[str, str], report_figures: dict[str, str]) -> dict[str, str]:
    metadata = _arxiv_metadata(pandoc, document)
    env, engine = _tex_environment()
    header = Path(__file__).with_name("arxiv-header.tex").resolve()
    hashes[header.name] = _sha256(header)
    with TemporaryDirectory(prefix=".arxiv-", dir=output.parent) as scratch:
        stage = Path(scratch)
        figures = _stage_figures(document, source, stage, Path("figures"), format="arxiv",
                                 hashes=hashes, report_figures=report_figures)
        shutil.copyfile(bibliography, stage / bibliography.name)
        tex = stage / "manuscript.tex"
        pandoc.convert_text(
            json.dumps(document), to="latex", format="json", outputfile=str(tex),
            extra_args=[*PANDOC_ARGS, f"--bibliography={stage / bibliography.name}",
                        f"--include-in-header={header}", "--variable=documentclass:article",
                        "--variable=geometry:margin=1in"],
        )
        _compile_tex(stage, env)
        archive = stage / f"{output.stem}_source.tar.gz"
        _archive(stage, archive, [Path(tex.name), Path(bibliography.name), *sorted(figures)])
        handoff = stage / f"{output.stem}_arXiv_metadata.txt"
        handoff.write_text(metadata, encoding="ascii")
        hashes[tex.name] = _sha256(tex)
        for product in (archive, handoff, stage / "manuscript.pdf"):
            destination = output if product.suffix == ".pdf" else output.with_name(product.name)
            hashes[destination.name] = _sha256(product)
            product.replace(destination)
    return {"pdftex": engine}


def _render_docx(pandoc, document, source: Path, bibliography: Path, output: Path,
                 hashes: dict[str, str], report_figures: dict[str, str]) -> None:
    with TemporaryDirectory(prefix=".docx-", dir=output.parent) as scratch:
        stage = Path(scratch)
        _stage_figures(document, source, stage, Path("figures"), format="docx",
                       hashes=hashes, report_figures=report_figures)
        product = stage / output.name
        pandoc.convert_text(
            json.dumps(document), to="docx", format="json", outputfile=str(product),
            extra_args=[*PANDOC_ARGS, f"--bibliography={bibliography}", f"--resource-path={stage}"],
        )
        hashes[output.name] = _sha256(product)
        product.replace(output)


def render(manuscript: Path, output: Path, *, format: str = "typst") -> None:
    import pypandoc

    manuscript, output = manuscript.resolve(), output.resolve()
    if format not in DEFAULT_OUTPUTS:
        raise ValueError(f"Unknown render format: {format}")
    suffix = Path(DEFAULT_OUTPUTS[format]).suffix
    if output.suffix.lower() != suffix:
        raise ValueError(f"Output must be a {suffix[1:].upper()} path")
    expanded, hashes, report_figures = _expand(manuscript)
    document = json.loads(pypandoc.convert_text(
        expanded, to="json", format="markdown", extra_args=["--fail-if-warnings"],
    ))
    source = manuscript.parent
    bibliography = source / "references.bib"
    hashes[bibliography.name] = _sha256(bibliography)
    if "csl" in document["meta"]:
        style = _within(source, _meta_text(pypandoc, document, document["meta"]["csl"]))
        hashes[style.relative_to(source).as_posix()] = _sha256(style)
        document["meta"]["csl"] = {"t": "MetaString", "c": str(style)}
    output.parent.mkdir(parents=True, exist_ok=True)
    versions = {"pypandoc-binary": version("pypandoc-binary")}
    if format == "typst":
        import typst

        layout = source / "layout.typ"
        hashes[layout.name] = _sha256(layout)
        _stage_figures(document, source, output.parent, Path(output.stem + "_figures"), format="typst",
                       hashes=hashes, report_figures=report_figures)
        typeset = output.with_suffix(".typ")
        pypandoc.convert_text(
            json.dumps(document), to="typst", format="json", outputfile=str(typeset),
            extra_args=[*PANDOC_ARGS, f"--bibliography={bibliography}", f"--include-in-header={layout}",
                        "--variable=mainfont:DejaVu Serif"],
        )
        matplotlib = distribution("matplotlib")
        fonts = matplotlib.locate_file("matplotlib/mpl-data/fonts/ttf")
        typst.compile(str(typeset), output=str(output), font_paths=[str(fonts)], ignore_system_fonts=True)
        hashes.update({path.name: _sha256(path) for path in (typeset, output)})
        versions.update(typst=version("typst"), matplotlib=matplotlib.version)
        manifest_path = output.with_name("render_manifest.json")
    elif format == "arxiv":
        versions.update(_render_arxiv(pypandoc, document, source, bibliography, output, hashes, report_figures))
        manifest_path = output.with_name(output.stem + "_render_manifest.json")
    else:
        _render_docx(pypandoc, document, source, bibliography, output, hashes, report_figures)
        manifest_path = output.with_name(output.stem + "_docx_render_manifest.json")
    manifest = {
        "format": format, "sources_and_outputs_sha256": hashes, "renderer_versions": versions,
        "pandoc_version": str(pypandoc.get_pandoc_version()),
        "scope": "Document generation provenance, not independent scientific verification or publication approval",
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"manuscript": str(manuscript), suffix[1:]: str(output), "bytes": output.stat().st_size}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path(__file__).with_name("manuscript.md"))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--format", choices=DEFAULT_OUTPUTS, default="typst")
    arguments = parser.parse_args()
    default = DEFAULT_OUTPUTS[arguments.format]
    render(arguments.input, arguments.output or Path(__file__).with_name(default), format=arguments.format)
