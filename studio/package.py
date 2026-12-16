"""Create a repeatable source distribution of the local HDDP Studio app."""
from pathlib import Path
import hashlib
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[1]
PORTABLE = ROOT / "studio/portable"


def inputs():
    for name in ("LICENSE", "scripts/run-msjl.jl", "scripts/msjl-examples.jl", "scripts/plot-thrust.jl",
                 "studio/cases.jl", "studio/server.jl", "studio/start.jl", "studio/test.jl"):
        yield name, ROOT / name
    for folder in ("two_arc_rendezvous", "solar_transfer_40", "circular_orbit_coast",
                   "inclined_ellipse_coast", "equatorial_orbit_step", "far_node_step", "case001"):
        for path in sorted((ROOT / "examples/missions" / folder).glob("*.toml")):
            yield path.relative_to(ROOT).as_posix(), path
    for name in ("index.html", "app.js", "plots.js", "style.css", "mark.svg"):
        yield "studio/web/" + name, ROOT / "studio/web" / name
    for name in ("launch.jl", "Project.toml", "Manifest-v1.12.toml", "README.md",
                 "Start-HDDP.cmd", "Start-HDDP.command"):
        yield name, PORTABLE / name
    for path in sorted((ROOT / "src").rglob("*.jl")):
        yield path.relative_to(ROOT).as_posix(), path


def build(destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(destination, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name, path in inputs():
            if path.is_symlink() or not path.resolve().is_relative_to(ROOT):
                raise ValueError(path)
            data = path.read_bytes().replace(b"\r\n", b"\n")
            if name == "README.md":
                # The portable guide moves to the same directory as LICENSE in the ZIP.
                data = data.replace(b"](../../LICENSE)", b"](LICENSE)")
            if name.endswith(".cmd"):
                data = data.replace(b"\n", b"\r\n")
            item = zipfile.ZipInfo("HDDP-Studio/" + name)
            item.create_system = 3
            item.external_attr = (0o100755 if name.endswith(".command") else 0o100644) << 16
            archive.writestr(item, data, compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(destination) as archive:
        if archive.testzip() is not None:
            raise RuntimeError("ZIP integrity check failed")
    print(hashlib.sha256(destination.read_bytes()).hexdigest(), destination.name)


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "dist/HDDP-Studio.zip")
