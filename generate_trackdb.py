#!/usr/bin/env python3
"""Generate a UCSC assembly-hub trackDb from an existing template and files."""
import argparse
from html import escape
import os
from pathlib import Path
import re
import sys
import tempfile



def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", help="Genome output prefix (without .fasta)")
    parser.add_argument("--template", default=str(Path(__file__).resolve().with_name("trackDb.txt")),
                        help="Template trackDb.txt (default: beside this script)")
    parser.add_argument("--output", help="Output file (default: PREFIX directory/trackDb.generated.txt)")
    parser.add_argument("--base", help="Base prefix for AGP-derived and RepeatMasker tracks")
    parser.add_argument("--cyto", help="Ideogram bigBed path")
    parser.add_argument("--gc-window", type=int, default=5, help="GC window size (default: 5)")
    parser.add_argument("--gc-bw", help="GC bigWig path")
    parser.add_argument("--hifi-cram", help="HiFi CRAM path")
    parser.add_argument("--hifi-index", help="HiFi CRAI index (default: detect beside CRAM)")
    parser.add_argument("--ref-url", default=os.environ.get("CRAM_REF_URL", ""),
                        help="HTTP(S) MD5 reference URL containing %%s")
    parser.add_argument("--annotations", nargs="*", help="GFF/GFF3 input paths; matching .bb files are used")
    parser.add_argument("--annotation-name-indexed", action="store_true",
                        help="Enable name searches on gene annotation bigBeds built with a name index")
    args = parser.parse_args()
    if args.gc_window <= 0:
        parser.error("--gc-window must be positive")
    if args.ref_url and not re.match(r"^https?://.*%s", args.ref_url):
        parser.error("--ref-url must be an HTTP(S) URL containing %s")
    return args


def main():
    args = parse_args()
    prefix = args.prefix
    base = args.base or (prefix[:-len(".masked")] if prefix.endswith(".masked") else prefix)
    outdir = Path(prefix).parent
    output = Path(args.output) if args.output else outdir / "trackDb.generated.txt"
    template = Path(args.template)
    if template.resolve() == output.resolve() or (
        template.exists() and output.exists() and template.samefile(output)
    ):
        raise SystemExit("ERROR: template and output must be different files")
    if not template.is_file():
        warn(f"template not found: {template}; using default track settings")
    cyto = args.cyto or str(outdir / "cytoBandIdeo.bigBed")
    gc_window = str(args.gc_window)
    gc_bw = args.gc_bw or f"{prefix}.gc{gc_window}Base.bw"
    cram = args.hifi_cram or prefix + ".HiFi.cram"
    if not args.hifi_cram and not Path(cram).is_file() and base != prefix:
        legacy_cram = base + ".HiFi.cram"
        if Path(legacy_cram).is_file():
            cram = legacy_cram
    index = args.hifi_index
    if not index:
        possible = [cram + ".crai"]
        if cram.endswith(".cram"):
            possible.append(cram[:-len(".cram")] + ".crai")
        index = next((path for path in possible if nonempty(path)), "")
    ref_url = args.ref_url
    annotations = args.annotations if args.annotations is not None else [
        prefix + suffix for suffix in (".BRAKER1.gff", ".BRAKER2.gff", ".BRAKER4.gff")
    ]
    def relative(path):
        # Do not resolve symlinks: the hub may serve a symlink under its own URL.
        return os.path.relpath(os.path.abspath(path), os.path.abspath(output.parent))

    templates = read_template(template)
    stanzas = {}
    used_templates = set()
    # Preserve display preferences, not species-specific labels, links, data
    # references, composite relationships, or settings tied to an old schema.
    display_keys = {
        "priority", "visibility", "group", "color", "altColor", "colorByStrand",
        "autoScale", "maxHeightPixels", "graphTypeDefault", "gridDefault",
        "windowingFunction", "viewLimits", "alwaysZero", "itemRgb",
        "bamColorMode", "bamGrayMode", "showNames", "maxWindowToDraw",
        "minAliQual", "indelDoubleInsert", "indelQueryInsert", "baseColorDefault",
        "baseColorUseSequence", "showDiffBasesAllScales", "showDiffBasesMaxZoom",
    }

    def add(track, path, kind, short, long, defaults, source=None, extra=None):
        if not nonempty(path):
            warn(f"Not adding {track}: missing or empty data file {path}")
            return
        if track in stanzas:
            raise SystemExit(f"ERROR: duplicate generated track ID: {track}")
        source = source or track
        inherited = templates.get(source, {})
        used_templates.add(source)
        settings = {
            "track": track, "shortLabel": short, "longLabel": long,
            "type": kind, "bigDataUrl": relative(path),
            **defaults,
        }
        settings.update({k: v for k, v in inherited.items() if k in display_keys})
        if extra:
            settings.update(extra)
        # Use an existing local description named in the template, if present;
        # otherwise use (and, if needed, generate) a track-specific HTML page.
        html = inherited.get("html", "")
        if html and not html.startswith(("http:", "https:")):
            html_path = Path(html if html.endswith(".html") else html + ".html")
            if not html_path.is_absolute() and nonempty(output.parent / html_path):
                settings["html"] = html_path.as_posix()
        settings.setdefault("html", f"{track}.html")
        stanzas[track] = settings

    add("assembly", base + ".assembly.bb", "bigBed 6", "Assembly",
        "Assembly components", {"visibility": "pack", "group": "map", "priority": "10",
                                "colorByStrand": "150,100,30 230,170,40"})
    add("gap", base + ".gap.bb", "bigBed 4", "Assembly gaps",
        "Assembly gaps", {"visibility": "dense", "group": "map", "priority": "11",
                          "color": "80,80,80"})
    add("cytoBandIdeo", cyto, "bigBed 4 +", "cytoBandIdeo",
        "Chromosome ideogram with cytogenetic bands", {"group": "map"})
    add(f"gc{gc_window}Base", gc_bw, "bigWig 0 100", "GC Percent",
        f"GC Percent in {gc_window}-Base Windows",
        {"group": "map", "autoScale": "off", "viewLimits": "0:100",
         "maxHeightPixels": "128:36:16", "windowingFunction": "mean"},
        source=f"gc{gc_window}Base" if f"gc{gc_window}Base" in templates else "gc5Base")
    add("repeatMasker", base + ".RepeatMasker.bb", "bigBed 4", "RepeatMasker",
        "RepeatMasker annotation", {"group": "annotation"})

    # Assign unique stable IDs to each supplied annotation; use the actual stem
    # when it is not prefixed by the genome filename.
    genome_name = Path(prefix).name
    base_name = Path(base).name
    for gff in annotations:
        stem = os.path.splitext(gff)[0]
        name = Path(stem).name
        for prefix_name in sorted({genome_name, base_name}, key=len, reverse=True):
            if name.startswith(prefix_name + "."):
                name = name[len(prefix_name) + 1:]
                break
        track = re.sub(r"[^A-Za-z0-9_]", "_", name)
        if not track or not re.match(r"[A-Za-z_]", track):
            track = "annotation_" + track
        descriptions = {
            "BRAKER1": "BRAKER annotation with protein evidence",
            "BRAKER2": "BRAKER annotation with RNA-seq evidence",
            "BRAKER4": "BRAKER annotation with RNA-seq and protein evidence",
        }
        add(track, stem + ".bb", "bigBed 12", name[:17],
            descriptions.get(name, f"Gene annotation: {name}"),
            {"group": "annotation", "visibility": "pack"},
            extra={"searchIndex": "name"} if args.annotation_name_indexed else None)

    for track, suffix, label, color, group in (
        ("rnaSeqCoverage", ".RNASeq.bw", "RNA-seq coverage", "89,92,171", "annotation"),
        ("hifiCoverage", ".HiFi.bw", "HiFi coverage", "38,120,143", "map"),
    ):
        add(track, prefix + suffix, "bigWig", label, label + " (read depth)",
            {"group": group, "visibility": "full", "autoScale": "on",
             "alwaysZero": "on", "windowingFunction": "mean", "color": color,
             "maxHeightPixels": "100:50:20"})

    if nonempty(cram) and not (index and nonempty(index)):
        warn(f"Not adding hifiReads: CRAI index missing or empty for {cram}")
    if index and nonempty(index):
        if not ref_url:
            warn("HiFi CRAM may require a reachable MD5 reference server; use --ref-url")
        extra = {"bigDataIndex": relative(index)}
        if ref_url:
            extra["refUrl"] = ref_url
        add("hifiReads", cram, "bam", "HiFi reads", "PacBio HiFi read alignments",
            {"group": "map", "visibility": "pack", "bamColorMode": "strand",
             "showNames": "off", "maxWindowToDraw": "100000",
             "indelDoubleInsert": "on", "indelQueryInsert": "on",
             "baseColorDefault": "itemBases", "baseColorUseSequence": "lfExtra"},
            extra=extra)

    for track in templates.keys() - used_templates:
        warn(f"Template track not generated for this assembly: {track}")
    if not stanzas:
        raise SystemExit("ERROR: no valid track files to register")

    # Preserve template order for matching tracks, add new tracks after them.
    ordered = [stanzas.pop(track) for track in templates if track in stanzas]
    ordered.extend(stanzas.values())
    output.parent.mkdir(parents=True, exist_ok=True)
    # Write supporting metadata before publishing the trackDb that references it.
    ensure_groups(output.parent / "groups.txt", ordered)
    ensure_descriptions(output.parent, ordered, gc_window)
    atomic_write(output, "".join(
        "\n".join(f"{k} {v}" for k, v in stanza.items()) + "\n\n"
        for stanza in ordered
    ))
    print(f"Generated {output} with {len(ordered)} tracks.")


def atomic_write(path, content):
    """Publish text atomically with permissions suitable for a web server."""
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8",
                                     dir=path.parent, prefix=".hubmeta.",
                                     delete=False) as handle:
        tmp_name = handle.name
        try:
            handle.write(content)
            handle.flush()
            os.chmod(tmp_name, 0o644)
            os.replace(tmp_name, path)
        finally:
            if os.path.exists(tmp_name):
                os.unlink(tmp_name)


def ensure_groups(path, tracks):
    """Create groups.txt, or append only groups not already defined."""
    previous = path.read_text(encoding="utf-8") if path.is_file() else ""
    existing = set(re.findall(r"(?m)^\s*name[ \t]+(\S+)", previous))
    priorities = re.findall(r"(?m)^\s*priority[ \t]+([0-9]+(?:\.[0-9]+)?)", previous)
    priority = max((float(value) for value in priorities), default=0)
    groups = list(dict.fromkeys(track["group"] for track in tracks if "group" in track))
    labels = {"map": "Mapping and Sequencing", "annotation": "Gene and Repeat Annotations"}
    new = []
    for group in groups:
        if group in existing:
            continue
        priority += 1
        label = labels.get(group, group.replace("_", " "))
        new.append(f"name {group}\nlabel {label}\npriority {priority:g}\ndefaultIsClosed 0")
    if new:
        content = (previous.rstrip() + "\n\n" if previous.strip() else "") + "\n\n".join(new) + "\n"
        atomic_write(path, content)
        print(f"Updated {path}: added {len(new)} group(s).")


def ensure_descriptions(directory, tracks, gc_window):
    """Generate meaningful descriptions; retain any existing nonempty page."""
    methods = {
        "assembly": "Assembly component coordinates and orientations, extracted from the AGP file and converted to BED6.",
        "gap": "Assembly gaps (AGP component types N and U), converted to BED4.",
        "cytoBandIdeo": "One uniformly stained ideogram band per reference sequence, derived from chromosome sizes. This is not experimentally determined cytogenetic banding.",
        f"gc{gc_window}Base": f"GC percentage calculated by hgGcPercent in {gc_window}-base windows and converted to bigWig.",
        "repeatMasker": "RepeatMasker intervals converted to BED4 and bigBed. The track provides repeat locations and names.",
        "rnaSeqCoverage": "RNA-seq alignment depth calculated from CRAM with bedtools genomecov -split. Skipped reference regions and deletions are not counted.",
        "hifiCoverage": "PacBio HiFi alignment depth calculated from CRAM with bedtools genomecov -split. Skipped reference regions and deletions are not counted.",
        "hifiReads": "Individual PacBio HiFi read alignments and nucleotide sequences from the indexed CRAM file. Zoom in to inspect bases and alignment differences.",
    }
    for track in tracks:
        path = directory / track["html"]
        if nonempty(path):
            continue
        if path.exists() and not path.is_file():
            raise SystemExit(f"ERROR: description path is not a file: {path}")
        title = track["longLabel"]
        method = methods.get(track["track"],
                             "Gene models converted from GFF/GFF3 to GTF, genePred, BED12 and bigBed.")
        document = (
            f"<h2>{escape(title)}</h2>\n"
            f"<h3>Description and methods</h3>\n<p>{escape(method)}</p>\n"
            f"<h3>Data file</h3>\n<p><code>{escape(track['bigDataUrl'])}</code></p>\n"
        )
        atomic_write(path, document)
        print(f"Created {path}.")


def warn(message):
    print(f"WARNING: {message}", file=sys.stderr)

def read_template(path):
    tracks = {}
    current = None
    if not path.is_file():
        return tracks
    for lineno, line in enumerate(path.read_text().splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split(None, 1)
        if len(fields) != 2:
            raise SystemExit(f"ERROR: malformed template line {lineno}: {line}")
        key, value = fields
        if key == "track":
            if value in tracks:
                raise SystemExit(f"ERROR: duplicate track in template: {value}")
            current = tracks[value] = {}
        elif current is not None:
            current[key] = value
        else:
            warn(f"Ignoring unsupported template directive: {line}")
    return tracks

def nonempty(path):
    p = Path(path)
    return p.is_file() and p.stat().st_size > 0


if __name__ == "__main__":
    main()

