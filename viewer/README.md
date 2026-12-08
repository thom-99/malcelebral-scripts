# Xenium core viewer

Run the commands below from `scripts/viewer/` with Python 3.11 or newer. The exporter produces HTML that opens directly from disk. All controls, overlays and the TIFF decoder are included. The browser reads the selected TIFF locally. If tifffile reports a missing codec while reading a compressed mask, install `imagecodecs`.

```bash
python -m pip install -r requirements.txt
cp project.example.json project.json
cp cores.example.csv cores.csv
```

In `project.json`, set `core_manifest` to `cores.csv` and enter the actual per-plate Parquet path. In `cores.csv`, confirm the example plate and core IDs against Seurat and confirm the TIFF paths. Keep IDs and endotypes as recorded. All relative paths in the JSON and manifest resolve against the JSON file's directory. The manifest can include optional `donor_id`, `brain_area` and `endotype` values for cores whose metadata is maintained separately.

## Inspect Plate 2 Core 01

The supplied example can run inspection directly if its TIFF paths match your machine. Inspection does not read the transcript Parquet.

```bash
python export_viewer.py --project project.example.json --core Plate2_Core01 --inspect
```

With your own paths configured, run:

```bash
python export_viewer.py --project project.json --core Plate2_Core01 --inspect --patch 4700 4700
python export_viewer.py --project project.json --core Plate2_Core01 --inspect --patch 0 0
```

If inspection reports a project config JSON error, compare the named file with `project.example.json`. If it reports a TIFF ImageDescription error, check that `image_path` points to the original microscopy crop with calibration on its first TIFF page. The two mask paths have separate manifest columns.

The supplied TIFF description records four channels, a 9412 × 9411 pixel crop and 0.2125 µm per pixel. The crop differences agree with the reported image dimensions. A decoded channel occupies 177,152,664 bytes. The actual storage mount was unavailable during implementation. TIFF page layout, compression, observed mask labels, mask provenance, Seurat label mapping, registration and performance on this core all need real-file checks.

The inspection report gives the TIFF layout, crop calibration, mask shape, dtype, range, presence of zero, number of nonzero labels, a 12 × 12 pixel patch and the metadata join counts. Inspect additional patches with `--patch X Y` if the first patches are empty. Confirm which file contains cell instances and whether zero is background. Set `cell_mask_verified` to `true` after confirming the source and label convention. Set `tissue_mask_verified` to `true` after confirming that the core mask represents tissue with zero background and one foreground value. The candidate cell mask can be viewed while those confirmations are pending.

## Open one original-resolution core

```bash
python export_viewer.py --project project.json --core Plate2_Core01 \
  --genes PECAM1 VWF CLDN5 --output core01.html
```

Open `core01.html` and select `cores/core_01.tif`. Check the DAPI, Boundary and 18S channels, including the centre and several separated regions near the crop edges at 1:1. Compare outlines with plausible cell edges and record any shift. If independently verified plate centroids exist, convert them with the same crop formula and compare them with the matching mask centroids. The exporter prints HTML size and geometry extraction time. The viewer reports active-channel decode time and pixel buffer size. Record browser process memory separately with the browser's task manager.

Use **Open TIFF** and **Channel** in the top bar. Drag to pan, scroll to zoom, and click a cell to inspect it. Use **Draw rectangle** for region counts and CSV export. Brightness, contrast, filters and polygon selection are under **More settings**.

The offline decoder supports independent, unsigned 16-bit, top-left grayscale pages in classic TIFF or BigTIFF, using strips or tiles, uncompressed, LZW or Deflate, with optional horizontal differencing. It reads a page directory at a time and decodes pixel segments only for the active channel. One native-resolution channel buffer and a viewport-sized display buffer serve the image view. A TIFF outside this layout produces an explicit error. Retain the `--inspect` report and the browser error if Core 01 uses an unsupported layout.

Add `--embed-tiff` for one portable file. Embedded mode adds the original TIFF as base64 and uses additional browser memory to reconstruct the file. Add `--strict-identity` to require a matching SHA-256, useful if core TIFFs can have indistinguishable calibration. Browser SHA-256 verification temporarily reads the full file. File selection always checks shape, page dimensions, crop origin, scale and channel names.

## Metadata and endotype export

```bash
Rscript export_metadata.R /path/to/processed.qs2 metadata.csv
```

Alternatively, source `export_metadata.R` and call `export_viewer_metadata(seurat, "metadata.csv")`. Add `"cell_metadata": "metadata.csv"` to the project JSON. Only pass a third argument to the R script if it names a column with verified mask-label provenance. A verified join from a separate mapping table can supply `mask_label` in the same CSV keyed by `plate_core_id` and `seurat_id`. Keep the actual Seurat names. The viewer reports unresolved joins and stops on duplicate mappings or conflicting endotypes. Fields are preserved as supplied, with blank values representing missing metadata. The exporter omits `distance_to_infection_um` from display pending validation of its grouping across plates.

```bash
python export_viewer.py --project project.json --endotype "ENDOTYPE_VALUE" \
  --genes all --output endotype_view
```

Open `endotype_view/index.html`. Each core has its own HTML, calibration and per-plate molecule query.

## Coordinates and counts

Core pixels start at the upper left and increase rightward and downward. Parquet coordinates are converted with `core_px = plate_um / scale_um_per_px - crop_origin_px`. Pixel indices are `[floor(y), floor(x)]` after checking the original crop bounds. A pixel covers the half-open unit square starting at its integer index. Segmentation centroids average foreground pixel centres. Molecule coordinates retain fractional pixels. Points and outlines share the image's pan and zoom.

QV defaults to 20 and can be set with `--min-qv`. The gene toggles define the queried set. Rectangle selection includes the left and top edges and excludes the right and bottom edges. Polygon selection uses even-odd crossings with the same half-open edge convention for axis-aligned edges. Coordinate counts include background molecules by default. Cell selection uses segmentation centroids and any active cell filter. Counts assigned to selected cells use 2D mask membership and can include molecules beyond the drawn region. These are counts of the exported genes. With a verified tissue mask, tissue-only rectangle density divides by the exact overlap with foreground pixel squares. Crop-wide rectangle density uses rectangle area. Polygon density and density with a cell restriction are currently omitted.

## Synthetic fixture

```bash
python fixture.py /tmp/xenium-fixture
python export_viewer.py --project /tmp/xenium-fixture/project.json \
  --core Plate2_Core01 --genes PECAM1 VWF CLDN5 --embed-tiff \
  --output /tmp/xenium-fixture/core02.html
```

At QV 20, the fixture's Plate 2 rectangle `[4,15) × [3,15)` contains three PECAM1 and one VWF molecule. One PECAM1 molecule in the rectangle is in background. Only label 1 has its centroid inside the rectangle. Two PECAM1 and zero VWF molecules belong to that cell. A VWF molecule exactly at the right edge is excluded. The same endotype selects Plate 1 and Plate 2, which have different crop origins and molecule counts despite sharing the TIFF filename.

Headless Chrome with networking disabled opened the moved embedded file and the external-image viewer. The fixture checks covered wrong-core rejection, channel switching, panning, cell hit testing, rectangle and polygon selection, tissue and cell filters, CSV export and comparison with independent Python counts. Decoder checks compared every sample for three channels of classic stripped TIFF and tiled Deflate BigTIFF with horizontal differencing. A separate LZW TIFF also matched its original samples. The embedded fixture was about 42 kB. Its decode completed within the viewer's 0.01-second display precision.
