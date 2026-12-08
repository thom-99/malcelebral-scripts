"""Generate a small two-plate project with known pixel, molecule and label positions."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import tifffile


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def make_fixture(directory):
    directory.mkdir(parents=True, exist_ok=True)
    cores, metadata, plates = [], [], {}
    for plate_number in (1, 2):
        plate = f"Plate{plate_number}"
        core = f"{plate}_Core01"
        prefix = Path(plate)
        (directory / prefix).mkdir(exist_ok=True)
        height, width = 32, 36
        x0, y0 = 100 * plate_number, 200
        crop = [x0, x0 + width, y0, y0 + height]
        desc = {"axes": "CYX", "channels": ["DAPI", "Boundary", "18S", "Vimentin_aSMA"],
                "crop_px": crop, "crop_um": [value * .25 for value in crop],
                "scale_um_per_px": .25, "shape": [4, height, width]}
        mask = np.zeros((height, width), dtype=np.int32)
        mask[3:12, 4:13] = 1
        mask[6:15, 13:21] = 7
        mask[-4:, -5:] = 31
        roi = np.zeros_like(mask)
        roi[2:29, 1:32] = 1
        y, x = np.indices(mask.shape)
        image = np.stack([plate_number * 1000 + channel * 5000 + 100 * (mask != 0) + 10*y + x
                          for channel in range(4)]).astype("uint16")
        # Cover sequential strips, tiled Deflate, both byte orders and both header layouts.
        storage = ({"rowsperstrip": 5} if plate_number == 1
                   else {"tile": (16, 16), "compression": "deflate", "predictor": True,
                         "bigtiff": True, "byteorder": ">"})
        tifffile.imwrite(directory / prefix / "core_01.tif", image, description=json.dumps(desc),
                         metadata=None, photometric="minisblack", **storage)
        tifffile.imwrite(directory / prefix / "cell_mask.tif", mask)
        tifffile.imwrite(directory / prefix / "tissue_mask.tif", roi)
        # The ROI [4, 15) × [3, 15) includes a background molecule and an exact lower edge.
        # A VWF molecule at x=15 and a PECAM1 molecule below QV 20 are excluded.
        molecules = [(4, 3, "PECAM1", 20), (12.99, 11.99, "PECAM1", 30),
                     (13, 6, "VWF", 30), (15, 6, "VWF", 30), (14.99, 2, "VWF", 30),
                     (13.5, 5, "PECAM1", 25), (5, 5, "PECAM1", 19),
                     (width, 8, "PECAM1", 40), (width-.25, height-.25, "CLDN5", 30)]
        if plate_number == 1:
            molecules.append((6., 6., "PECAM1", 30))
        pq.write_table(pa.table({
            "x_location": [(x0 + a) * .25 for a, _, _, _ in molecules],
            "y_location": [(y0 + b) * .25 for _, b, _, _ in molecules],
            "feature_name": [gene for _, _, gene, _ in molecules],
            "qv": [qv for _, _, _, qv in molecules],
        }), directory / prefix / "transcripts.parquet")
        plates[plate] = {"transcripts_path": str(prefix / "transcripts.parquet")}
        cores.append({"plate": plate, "plate_core_id": core, "image_path": str(prefix / "core_01.tif"),
                      "core_mask_path": str(prefix / "tissue_mask.tif"),
                      "cell_mask_path": str(prefix / "cell_mask.tif"),
                      "cell_mask_verified": "true", "tissue_mask_verified": "true"})
        for label, kind in [(1, "Endothelial"), (7, "Other"), ("", "")]:
            metadata.append({"seurat_id": f"{plate}_cell_{label or 'filtered'}", "plate": plate,
                             "plate_core_id": core, "endotype": "Synthetic Endotype", "donor_id": f"D{plate_number}",
                             "brain_area": "Synthetic area", "cell_type": kind, "mask_label": label})
    write_csv(directory / "cores.csv", cores)
    write_csv(directory / "metadata.csv", metadata)
    (directory / "project.json").write_text(json.dumps({
        "plates": plates, "core_manifest": "cores.csv", "cell_metadata": "metadata.csv",
    }, indent=2), encoding="utf-8")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python fixture.py DIRECTORY")
    make_fixture(Path(sys.argv[1]))
