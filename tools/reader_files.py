"""List the Section 5 sources distributed with the offline reader."""

from pathlib import Path, PurePosixPath


def reader_paths(root: Path) -> list[str]:
    """Use the package manifest so local files never enter the HTML."""
    paths = []
    section = root / "section5"
    manifest = (root / "SHA256SUMS").read_text(encoding="utf-8")
    for line in manifest.splitlines():
        _, name = line.split("  ", 1)
        if not name.startswith("section5/"):
            continue
        path = PurePosixPath(name).relative_to("section5")
        if path.suffix not in {".py", ".md", ".txt", ".json", ".csv"}:
            continue
        source = section / path
        if (any(part.startswith(".") for part in path.parts) or "\\" in name
                or source.resolve() != root.resolve() / "section5" / path):
            raise ValueError(f"Invalid reader path: {name}")
        if not source.is_file():
            raise FileNotFoundError(source)
        paths.append(path.as_posix())
    if not paths or len(paths) != len(set(paths)):
        raise ValueError("Expected a nonempty list of distinct reader sources")
    return sorted(paths)
