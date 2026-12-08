// Offline decoder for independent, top-left, 16-bit grayscale TIFF pages.
async function openTiff(blob) {
  async function read(offset, length) {
    if (!Number.isSafeInteger(offset) || !Number.isSafeInteger(length) ||
        offset < 0 || length < 0 || offset + length > blob.size) {
      throw Error("TIFF offset or byte count is outside the file");
    }
    return new DataView(await blob.slice(offset, offset + length).arrayBuffer());
  }
  const header = await read(0, Math.min(16, blob.size));
  const order = header.getUint16(0);
  if (order !== 0x4949 && order !== 0x4d4d) throw Error("Invalid TIFF byte order");
  const le = order === 0x4949;
  const magic = header.getUint16(2, le);
  const big = magic === 43;
  if (magic !== 42 && !big) throw Error("Invalid TIFF header");
  if (big && (header.getUint16(4, le) !== 8 || header.getUint16(6, le) !== 0)) {
    throw Error("Unsupported BigTIFF header");
  }
  const pointerSize = big ? 8 : 4;
  const countSize = big ? 8 : 2;
  const entrySize = big ? 20 : 12;
  const uint = (data, pos, size) => {
    const output = size === 8 ? Number(data.getBigUint64(pos, le)) :
      size === 4 ? data.getUint32(pos, le) : size === 2 ? data.getUint16(pos, le) : data.getUint8(pos);
    if (!Number.isSafeInteger(output)) throw Error("TIFF integer exceeds browser precision");
    return output;
  };
  let next = uint(header, big ? 8 : 4, pointerSize);
  const pages = [];
  const visited = new Set();
  const relevant = new Set([256,257,258,259,262,266,270,273,274,277,278,279,284,317,322,323,324,325,339]);
  const fieldSizes = {1:1, 2:1, 3:2, 4:4, 16:8};
  while (next !== 0) {
    if (visited.has(next) || pages.length >= 1024) throw Error("Invalid TIFF page chain");
    visited.add(next);
    const count = uint(await read(next, countSize), 0, countSize);
    if (count > 4096) throw Error("Invalid TIFF directory size");
    const directory = await read(next + countSize, count * entrySize + pointerSize);
    const tags = {};
    for (let i = 0; i < count; i++) {
      const start = i * entrySize;
      const tag = uint(directory, start, 2);
      if (!relevant.has(tag)) continue;
      const type = uint(directory, start + 2, 2);
      const n = uint(directory, start + 4, pointerSize);
      const size = fieldSizes[type];
      if (!size || !n || n > 10_000_000) throw Error("Unsupported TIFF field " + tag);
      const value = start + 4 + pointerSize;
      const inline = n * size <= pointerSize;
      const data = inline ? directory : await read(uint(directory, value, pointerSize), n * size);
      const base = inline ? value : 0;
      tags[tag] = type === 2
        ? new TextDecoder().decode(new Uint8Array(data.buffer, base, n)).replace(/\0+$/, "")
        : Array.from({length: n}, (_, j) => uint(data, base + j * size, size));
    }
    pages.push(tags);
    next = uint(directory, count * entrySize, pointerSize);
  }
  if (!pages.length) throw Error("TIFF has no image pages");
  return {blob, pages, le, description: JSON.parse(pages[0][270] || "{}")};
}

function tiffLzw(input, size) {
  const output = new Uint8Array(size);
  const prefix = new Uint16Array(4096);
  const suffix = new Uint8Array(4096);
  const stack = new Uint8Array(4097);
  let bit = 0, written = 0, width = 9, next = 258, previous = -1;
  while (bit + width <= input.length * 8) {
    let code = 0;
    for (let i = 0; i < width; i++, bit++) code = (code << 1) | ((input[bit >> 3] >> (7 - (bit & 7))) & 1);
    if (code === 256) {
      width = 9;
      next = 258;
      previous = -1;
      continue;
    }
    if (code === 257) break;
    if (code > next || (code === next && previous < 0)) throw Error("Invalid TIFF LZW code");
    let entry = code === next ? previous : code;
    let depth = 0;
    while (entry >= 258) {
      stack[depth++] = suffix[entry];
      entry = prefix[entry];
    }
    if (entry >= 256 || written + depth + 1 + Number(code === next) > size) throw Error("Invalid TIFF LZW segment");
    output[written++] = entry;
    while (depth) output[written++] = stack[--depth];
    if (code === next) output[written++] = entry;
    if (previous >= 0 && next < 4096) {
      prefix[next] = previous;
      suffix[next++] = entry;
      if (next === (1 << width) - 1 && width < 12) width++;
    }
    previous = code;
  }
  if (written !== size) throw Error("Unexpected TIFF LZW decoded length");
  return output.buffer;
}

async function decodeTiffChannel(tiff, channel, signal) {
  const {blob, pages, le} = tiff;
  const tags = pages[channel];
  if (!tags) throw Error("Requested TIFF channel page is missing");
  const v = (tag, fallback) => tags[tag]?.[0] ?? fallback;
  const width = v(256), height = v(257), compression = v(259, 1), predictor = v(317, 1);
  if (v(258) !== 16 || v(277, 1) !== 1 || v(339, 1) !== 1 || v(262) !== 1 ||
      v(274, 1) !== 1 || v(266, 1) !== 1 || ![1,5,8,32946].includes(compression) ||
      ![1,2].includes(predictor)) {
    throw Error("Unsupported channel layout, compression, orientation or predictor");
  }
  const tiled = Boolean(tags[324]);
  const offsets = tags[tiled ? 324 : 273], counts = tags[tiled ? 325 : 279];
  const blockWidth = tiled ? v(322) : width;
  const blockHeight = tiled ? v(323) : Math.min(height, v(278, height));
  const across = Math.ceil(width / blockWidth);
  const blocks = across * Math.ceil(height / blockHeight);
  if (!blockWidth || !blockHeight || offsets?.length !== blocks || counts?.length !== blocks) {
    throw Error("TIFF strip or tile layout does not match the channel dimensions");
  }
  const pixels = new Uint16Array(width * height);
  for (let i = 0; i < blocks; i++) {
    signal?.throwIfAborted();
    const x = (i % across) * blockWidth, y = Math.floor(i / across) * blockHeight;
    const spanX = Math.min(blockWidth, width - x), spanY = Math.min(blockHeight, height - y);
    const byteLength = 2 * blockWidth * (tiled ? blockHeight : spanY);
    if (offsets[i] + counts[i] > blob.size || !counts[i]) throw Error("Invalid TIFF segment offset or size");
    const part = blob.slice(offsets[i], offsets[i] + counts[i]);
    let bytes;
    if (compression === 1) bytes = await part.arrayBuffer();
    else if (compression === 5) bytes = tiffLzw(new Uint8Array(await part.arrayBuffer()), byteLength);
    else bytes = await new Response(part.stream().pipeThrough(new DecompressionStream("deflate"))).arrayBuffer();
    signal?.throwIfAborted();
    if (bytes.byteLength !== byteLength) throw Error("Unexpected TIFF segment decoded length");
    const data = new DataView(bytes);
    for (let row = 0; row < spanY; row++) {
      let sample = 0;
      for (let col = 0; col < spanX; col++) {
        const raw = data.getUint16(2 * (row * blockWidth + col), le);
        sample = predictor === 2 ? (sample + raw) & 65535 : raw;
        pixels[(y + row) * width + x + col] = sample;
      }
    }
  }
  return pixels;
}

function verifyTiff(tiff, expected) {
  for (const key of ["axes", "shape", "crop_px", "crop_um", "scale_um_per_px", "channels"]) {
    if (JSON.stringify(tiff.description[key]) !== JSON.stringify(expected[key])) {
      throw Error("TIFF " + key + " mismatch. Expected " + JSON.stringify(expected[key]) +
                  ", found " + JSON.stringify(tiff.description[key]));
    }
  }
  const [count, height, width] = expected.shape;
  if (tiff.pages.length !== count || tiff.pages.some(tags => tags[256]?.[0] !== width ||
                                                           tags[257]?.[0] !== height)) {
    throw Error("TIFF page count or dimensions disagree with the expected channel layout");
  }
}
