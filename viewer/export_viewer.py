"""Inspect Xenium core inputs and generate offline viewers."""

import argparse
import base64
import csv
import hashlib
import html
import json
import math
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import tifffile


HERE = Path(__file__).parent


def json_object(source, context, required):
    source = source.removeprefix("\ufeff")
    if not source.strip():
        raise ValueError(f"{context} is empty. Expected a JSON object with {', '.join(required)}.")
    try:
        value = json.loads(source)
    except json.JSONDecodeError as error:
        raise ValueError(
            f"{context} contains invalid JSON at line {error.lineno}, column {error.colno}: {error.msg}."
        ) from error
    if not isinstance(value, dict):
        raise ValueError(f"{context} must be a JSON object.")
    missing = [key for key in required if key not in value]
    if missing:
        raise ValueError(f"{context} is missing required fields: {', '.join(missing)}.")
    return value


def csv_rows(path, required=()):
    with path.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source)
        if not set(required).issubset(reader.fieldnames or []):
            raise ValueError(f"{path}: required columns are {', '.join(required)}")
        return list(reader)


def load_project(path):
    resolve = lambda value: path.parent / value
    config = json_object(path.read_text(encoding="utf-8"), f"Project config {path}",
                         ("core_manifest", "plates"))
    cores = {}
    for row in csv_rows(resolve(config["core_manifest"]),
                        ("plate", "plate_core_id", "image_path", "cell_mask_path")):
        core = row["plate_core_id"]
        if not core or core in cores or not row["plate"] or not row["image_path"] or not row["cell_mask_path"]:
            raise ValueError(f"Invalid or duplicate core manifest row: {row}")
        cores[core] = row
    metadata = defaultdict(list)
    if config.get("cell_metadata"):
        for row in csv_rows(resolve(config["cell_metadata"]),
                            ("seurat_id", "plate", "plate_core_id", "endotype")):
            core = row["plate_core_id"]
            if core in cores:
                if row["plate"] != cores[core]["plate"]:
                    raise ValueError(f"{core}: plate differs between metadata and manifest")
                metadata[core].append(row)
    identity = {}
    for core, row in cores.items():
        identity[core] = {key: row[key] for key in ("plate", "plate_core_id")}
        for field in ("donor_id", "brain_area", "endotype"):
            values = sorted({item[field] for item in [row, *metadata[core]] if item.get(field)})
            if field == "endotype" and len(values) > 1:
                raise ValueError(f"{core}: conflicting endotypes {values!r}")
            identity[core][field] = ", ".join(values)
    return config, resolve, cores, metadata, identity


def read_image(path):
    with tifffile.TiffFile(path) as tif:
        if not len(tif.pages):
            raise ValueError(f"{path}: TIFF has no image pages.")
        desc = json_object(
            tif.pages[0].description,
            f"TIFF ImageDescription on the first page of {path}",
            ("axes", "shape", "channels", "scale_um_per_px", "crop_px", "crop_um"),
        )
        shape = desc["shape"]
        if (desc["axes"] != "CYX" or len(shape) != 3 or
                any(type(v) is not int or v <= 0 for v in shape) or
                list(tif.series[0].shape) != shape or tif.series[0].dtype != np.dtype("uint16")):
            raise ValueError(f"{path}: expected a uint16 CYX series matching the TIFF description")
        channels, height, width = shape
        if (len(desc["channels"]) != channels or
                not all(isinstance(name, str) for name in desc["channels"]) or
                len(set(desc["channels"])) != channels):
            raise ValueError(f"{path}: invalid channel names")
        scale = desc["scale_um_per_px"]
        crop = desc["crop_px"]
        if len(crop) != 4 or any(type(v) is not int for v in crop):
            raise ValueError(f"{path}: crop_px must contain four integers")
        x0, x1, y0, y1 = crop
        if x1 - x0 != width or y1 - y0 != height:
            raise ValueError(f"{path}: crop_px dimensions differ from image dimensions")
        um = desc["crop_um"]
        if (not math.isfinite(scale) or scale <= 0 or len(um) != 4 or
                any(not math.isfinite(v) or abs(p * scale - v) > scale / 2 + 1e-8
                    for p, v in zip(crop, um))):
            raise ValueError(f"{path}: crop_um disagrees with crop_px at the recorded scale")
        pages = []
        for page in tif.pages:
            pages.append({
                "shape": list(page.shape), "dtype": str(page.dtype),
                "compression": int(page.compression), "segments": len(page.dataoffsets),
                "tiled": page.is_tiled, "predictor": int(page.predictor),
                "photometric": int(page.photometric),
                "samples_per_pixel": int(page.samplesperpixel),
                "orientation": int(page.tags[274].value) if 274 in page.tags else 1,
                "fill_order": int(page.tags[266].value) if 266 in page.tags else 1,
            })
        layout = {"byte_order": tif.byteorder, "bigtiff": tif.is_bigtiff, "pages": pages}
    return desc, layout


def mask_info(path, shape, patch):
    mask = tifffile.imread(path)
    if mask.shape != tuple(shape) or mask.dtype.kind not in "biu":
        raise ValueError(f"{path}: expected integer YX mask of shape {shape}, got {mask.shape} {mask.dtype}")
    labels = np.unique(mask)
    x, y = patch
    if not (0 <= x < shape[1] and 0 <= y < shape[0]):
        raise ValueError(f"Patch origin {patch} is outside the core")
    report = {
        "shape": list(mask.shape), "dtype": str(mask.dtype),
        "range": [int(labels[0]), int(labels[-1])],
        "zero_present": bool(np.any(labels == 0)),
        "distinct_nonzero": int(np.count_nonzero(labels)),
        "patch_xy": patch, "patch_values": mask[y:y+12, x:x+12].tolist(),
    }
    return mask, labels, report


def geometry(mask, labels):
    """Encode axis-aligned label transitions as exact, merged pixel-edge spans."""
    cells = np.zeros((len(labels), 3), dtype=np.float64)  # area, sum x, sum y
    edges = [[], []]
    for axis, image in enumerate((mask, mask.T)):
        previous = np.zeros(image.shape[1], dtype=mask.dtype)
        for line in range(image.shape[0] + 1):
            current = image[line] if line < image.shape[0] else np.zeros_like(previous)
            changed = previous != current
            start = np.flatnonzero(changed & np.r_[True, (previous[1:] != previous[:-1]) |
                                                   (current[1:] != current[:-1])])
            end = 1 + np.flatnonzero(changed & np.r_[(previous[1:] != previous[:-1]) |
                                                    (current[1:] != current[:-1]), True])
            spans = edges[axis]
            for a, b, before, after in zip(start.tolist(), end.tolist(),
                                           previous[start].tolist(), current[start].tolist()):
                spans.extend((line, a, b, before, after))
            if axis == 0 and line < image.shape[0]:
                cuts = np.r_[0, 1 + np.flatnonzero(current[1:] != current[:-1]), current.size]
                a, b = cuts[:-1], cuts[1:]
                indices = np.searchsorted(labels, current[a])
                lengths = b - a
                np.add.at(cells[:, 0], indices, lengths)
                np.add.at(cells[:, 1], indices, lengths * (a + b) / 2)
                np.add.at(cells[:, 2], indices, lengths * (line + 0.5))
            previous = current
    centroids = {int(label): [float(x / area), float(y / area)]
                 for label, (area, x, y) in zip(labels, cells) if label}
    return edges, centroids


def join_metadata(rows, labels):
    matches, seen = {}, set()
    missing, absent = 0, 0
    for row in rows:
        cell = row["seurat_id"]
        if not cell or cell in seen:
            raise ValueError(f"Missing or duplicate Seurat ID: {cell!r}")
        seen.add(cell)
        label = row.get("mask_label")
        if not label:
            missing += 1
            continue
        if not re.fullmatch(r"[1-9][0-9]*", label):
            raise ValueError(f"Invalid mask label {label!r} for {cell}")
        label = int(label)
        if label in matches:
            raise ValueError(f"Duplicate mapping for label {label}: {matches[label]['seurat_id']} and {cell}")
        matches[label] = {k: v or None for k, v in row.items()
                          if k not in {"plate", "plate_core_id", "mask_label", "distance_to_infection_um"}}
        absent += label not in labels
    matches = {label: row for label, row in matches.items() if label in labels}
    return matches, {"matched": len(matches), "outlines_without_metadata": len(labels) - len(matches),
                     "metadata_without_label": missing, "metadata_label_absent_from_mask": absent,
                     "duplicate_mappings": 0}


def tissue_spans(mask):
    if mask is None:
        return []
    spans = []
    for y, line in enumerate(mask):
        crossings = np.flatnonzero(np.diff(np.r_[False, line != 0, False])).tolist()
        for a, b in zip(crossings[::2], crossings[1::2]):
            spans.extend((y, a, b))
    return spans


def transcript_points(path, desc, genes, min_qv, mask, tissue):
    import pyarrow.dataset as ds

    x0, x1, y0, y1 = desc["crop_px"]
    scale = desc["scale_um_per_px"]
    # Float32 parquet fields must be promoted for comparisons against exact calibrated bounds.
    x, y = (ds.field(name).cast("double") for name in ("x_location", "y_location"))
    feature = ds.field("feature_name")
    predicate = ((x >= x0 * scale) & (x < x1 * scale) &
                 (y >= y0 * scale) & (y < y1 * scale) &
                 (ds.field("qv").cast("double") >= min_qv) & feature.is_valid())
    if genes != ["all"]:
        predicate &= feature.isin(genes)
    points = defaultdict(list)
    for batch in ds.dataset(path, format="parquet").to_batches(
            columns=["x_location", "y_location", "feature_name"], filter=predicate):
        x = batch[0].to_numpy().astype("float64") / scale - x0
        y = batch[1].to_numpy().astype("float64") / scale - y0
        valid = (x >= 0) & (x < x1 - x0) & (y >= 0) & (y < y1 - y0)
        x, y = x[valid], y[valid]
        col, row = np.floor(x).astype(np.intp), np.floor(y).astype(np.intp)
        names = [name for name, keep in zip(batch[2].to_pylist(), valid) if keep]
        for name, px, py, label, inside in zip(names, x.tolist(), y.tolist(),
                                              mask[row, col].tolist(),
                                              (tissue[row, col] != 0).tolist() if tissue is not None
                                              else [None] * len(row)):
            points[name].extend((px, py, label, inside))
    for gene in genes if genes != ["all"] else []:
        points.setdefault(gene, [])
    return dict(sorted(points.items()))


def script_json(data):
    return json.dumps(data, ensure_ascii=True, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")


def export_core(args, core, config, resolve, row, rows, identity, output):
    image = resolve(row["image_path"])
    desc, layout = read_image(image)
    h, w = desc["shape"][1:]
    patch = args.patch or (w // 2, h // 2)
    mask, labels, cell_report = mask_info(resolve(row["cell_mask_path"]), (h, w), patch)
    tissue = tissue_report = None
    if row.get("core_mask_path"):
        tissue, _, tissue_report = mask_info(resolve(row["core_mask_path"]), (h, w), patch)
    if labels[0] < 0 or labels[-1] > 2**53 - 1:
        raise ValueError(f"{core}: expected nonnegative, JavaScript-safe cell mask labels")
    if row.get("cell_mask_verified", "").lower() == "true" and not cell_report["zero_present"]:
        raise ValueError(f"{core}: declared verified cell mask has no observed zero background")
    matches, mapping = join_metadata(rows, set(map(int, labels)) - {0})
    report = {"identity": identity, "image": str(image), "description": desc, "layout": layout,
              "candidate_cell_mask": cell_report, "candidate_tissue_mask": tissue_report,
              "mapping": mapping, "cell_mask_verified": row.get("cell_mask_verified", "").lower() == "true",
              "tissue_mask_verified": row.get("tissue_mask_verified", "").lower() == "true"}
    if args.inspect:
        print(json.dumps(report, indent=2))
        return
    if (len(layout["pages"]) != desc["shape"][0] or
            any(p["shape"] != [h, w] or p["dtype"] != "uint16" or
                p["photometric"] != 1 or p["samples_per_pixel"] != 1 or p["orientation"] != 1 or
                p["fill_order"] != 1 or p["compression"] not in (1, 5, 8, 32946) or
                p["predictor"] not in (1, 2) for p in layout["pages"])):
        raise ValueError(f"{core}: TIFF layout is outside the offline decoder's supported subset. Run --inspect.")
    if report["tissue_mask_verified"] and (tissue is None or
                                           tissue_report["distinct_nonzero"] != 1 or
                                           not tissue_report["zero_present"]):
        raise ValueError(f"{core}: a verified tissue mask must contain zero and one foreground value")
    if not report["tissue_mask_verified"]:
        tissue = None
    start = time.perf_counter()
    edges, centroids = geometry(mask, labels)
    seconds = time.perf_counter() - start
    plate = row["plate"]
    points = transcript_points(resolve(config["plates"][plate]["transcripts_path"]), desc,
                               args.genes, args.min_qv, mask, tissue)
    sha256 = None
    if args.strict_identity:
        with image.open("rb") as source:
            sha256 = hashlib.file_digest(source, "sha256").hexdigest()
    data = {"identity": identity, "description": desc, "edges": edges, "centroids": centroids,
            "metadata": matches, "mapping": mapping, "points": points, "min_qv": args.min_qv,
            "point_columns": ["x_core_px", "y_core_px", "mask_label_at_xy", "inside_tissue_roi"],
            "image_name": image.name, "sha256": sha256, "has_tissue": tissue is not None,
            "tissue_spans": tissue_spans(tissue),
            "cell_mask_verified": report["cell_mask_verified"]}
    template = (HERE / "viewer.html").read_text(encoding="utf-8")
    before, after = template.split("<!-- PAYLOAD -->")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8") as file:
        file.write(before)
        file.write('<script id="payload" type="application/json">')
        file.write(script_json(data))
        file.write("</script>\n")
        if args.embed_tiff:
            file.write('<script id="embedded" type="application/octet-stream">')
            with image.open("rb") as source:
                for block in iter(lambda: source.read(3 * 256 * 1024), b""):
                    file.write(base64.b64encode(block).decode("ascii"))
            file.write("</script>\n")
        file.write(after.replace("/* TIFF_DECODER */", (HERE / "tiff.js").read_text(encoding="utf-8")))
    print(f"{core}: {sum(len(p) // 4 for p in points.values()):,} molecules, "
          f"{len(centroids):,} labels, {seconds:.2f} s boundary extraction. "
          f"Mapping {mapping}. {output} ({output.stat().st_size:,} bytes)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--core")
    selection.add_argument("--endotype")
    parser.add_argument("--genes", nargs="+", default=["all"])
    parser.add_argument("--min-qv", type=float, default=20)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--inspect", action="store_true", help="Report TIFF and mask contents without exporting")
    parser.add_argument("--patch", type=int, nargs=2, metavar=("X", "Y"))
    parser.add_argument("--embed-tiff", action="store_true")
    parser.add_argument("--strict-identity", action="store_true", help="Require a SHA-256 match before displaying a TIFF")
    args = parser.parse_args()
    if not args.inspect and args.output is None:
        parser.error("--output is required unless using --inspect")
    if not math.isfinite(args.min_qv) or ("all" in args.genes and args.genes != ["all"]):
        parser.error("Use a finite QV threshold and either 'all' or a list of genes")
    try:
        config, resolve, cores, metadata, identity = load_project(args.project)
        if args.core is not None:
            if args.core not in cores:
                raise ValueError(f"Unknown core {args.core!r}. Available: {', '.join(sorted(cores))}")
            selected = [args.core]
        else:
            selected = sorted(core for core in cores if identity[core]["endotype"] == args.endotype
                              and args.endotype)
            if not selected:
                values = sorted({record["endotype"] for record in identity.values()} - {""})
                raise ValueError(f"Unknown endotype {args.endotype!r}. Available: {', '.join(values) or '(none)'}")
        index_rows = []
        for core in selected:
            filename = "core-" + hashlib.sha256(core.encode()).hexdigest()[:16] + ".html"
            output = (None if args.inspect else args.output if args.core is not None
                      else args.output / filename)
            export_core(args, core, config, resolve, cores[core], metadata[core], identity[core], output)
            record = identity[core]
            index_rows.append('<tr><td><a href="' + filename + '">' + html.escape(core) + "</a></td>" +
                              "".join(f"<td>{html.escape(record[key])}</td>"
                                      for key in ("plate", "donor_id", "brain_area", "endotype")) + "</tr>")
        if args.endotype is not None and not args.inspect:
            (args.output / "index.html").write_text(
                '<!doctype html><meta charset="utf-8"><title>Xenium cores</title><h1>Xenium cores</h1>'
                '<table cellpadding="8"><thead><tr><th>Core</th><th>Plate</th><th>Donor</th>'
                '<th>Brain area</th><th>Endotype</th></tr></thead><tbody>' +
                "".join(index_rows) + "</tbody></table>", encoding="utf-8")
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"{error}\n")


if __name__ == "__main__":
    main()
