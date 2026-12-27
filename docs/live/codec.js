// Put the solver's packed bytes where codec.glsl can read them. This file, that
// one and src/apps/live_codec.hpp are the only ones that know the encoding.
export const codecTextures = (gl) => [
    ["words", gl.TEXTURE_2D],
    ["runs", gl.TEXTURE_2D],
    ["lists", gl.TEXTURE_2D],
    ["leaves", gl.TEXTURE_2D],
    ["layouts", gl.TEXTURE_2D],
    ["costs", gl.TEXTURE_3D],
];

// Kinds, as in src/core/brick.cpp: 0 is a branch, 1 a plane, then every side at
// two to eight bits.
const sides = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64];
const layouts = [
    { cells: 0, bits: 0, bytes: 12 },
    { cells: 0, bits: 0, bytes: 5 },
];
for (const cells of sides) {
    for (let bits = 2; bits <= 8; bits++) {
        const header = cells === 1 ? 3 : 6;
        layouts.push({
            cells,
            bits,
            bytes: header + Math.ceil(((cells + 1) ** 3 * bits) / 8),
        });
    }
}

// Pad to whole rows, because a texture is a rectangle.
function rows(array, width, spare = 0) {
    const height = Math.max(1, Math.ceil((array.length + spare) / width));
    const padded = new array.constructor(width * height);
    padded.set(array);
    return [height, padded];
}

// `tables` is what survey() returns for the same bytes.
export function uploadField(gl, unit, buffer, { runs, lists, leaves, costs }) {
    const table = new Float32Array(256 * 4);
    layouts.forEach(({ cells, bits, bytes }, i) => table.set([cells, bits, bytes], 4 * i));
    for (let i = 0; i < 256; i++) table[4 * i + 3] = stepSize(i);
    // One spare word, because reads of unaligned bits touch the next one.
    const [height, bytes] = rows(new Uint8Array(buffer), 1024, 4);
    const [runRows, runData] = rows(runs, 512);
    const [listRows, listData] = rows(lists, 2048);
    const [leafRows, leafData] = rows(leaves, 512);
    const plane = (...rest) => gl.texImage2D(gl.TEXTURE_2D, 0, ...rest);
    const block = (...rest) => gl.texImage3D(gl.TEXTURE_3D, 0, ...rest);
    // In the order of codecTextures.
    const uploads = [
        () =>
            plane(
                gl.R32UI,
                256,
                height,
                0,
                gl.RED_INTEGER,
                gl.UNSIGNED_INT,
                new Uint32Array(bytes.buffer),
            ),
        () => plane(gl.RG32UI, 256, runRows, 0, gl.RG_INTEGER, gl.UNSIGNED_INT, runData),
        () => plane(gl.R16UI, 2048, listRows, 0, gl.RED_INTEGER, gl.UNSIGNED_SHORT, listData),
        () => plane(gl.RG32UI, 256, leafRows, 0, gl.RG_INTEGER, gl.UNSIGNED_INT, leafData),
        () => plane(gl.RGBA32F, 256, 1, 0, gl.RGBA, gl.FLOAT, table),
        () => block(gl.R32F, 8, 8, 8, 0, gl.RED, gl.FLOAT, costs),
    ];
    uploads.forEach((upload, i) => {
        gl.activeTexture(gl.TEXTURE0 + unit + i);
        upload();
    });
}

const stepSize = (i) => 8 * 2 ** (-i / 12);

// Visit every record once and fill four tables.
//   leaves  two words per leaf: record offset, kind and depth, then its place
//   lists   runs of leaf numbers: the leaves in reach of one index cell
//   runs    two words per cell of a 32³ grid: the start of its run, then its length and
//           how many cells around it (itself included) are clear. A cell that is not
//           clear is split in eight. It has the number of the first part instead, and
//           the parts follow the grid with a one or zero for clear.
//   costs   the bytes stored for each cell of an 8³ grid. A leaf that is larger than
//           one such region is shared out evenly between the regions it covers.
// A cell is clear if every leaf in reach is above zero in all of it.
export function survey(bytes) {
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const costs = new Float32Array(8 ** 3);
    const found = [];
    // Returns the bytes of the record and everything below it.
    function visit(at, kind, depth, place) {
        let total = layouts[kind].bytes;
        if (kind) {
            found.push({ at, kind, depth, place });
        } else {
            let child = view.getUint32(at + 8, true);
            for (let c = 0; c < 8; c++) {
                const next = bytes[at + c];
                const steps = [c & 1, (c >> 1) & 1, c >> 2];
                total += visit(
                    child,
                    next,
                    depth + 1,
                    place.map((v, k) => 2 * v + steps[k]),
                );
                child += layouts[next].bytes;
            }
        }
        if (depth === 3 || (kind && depth < 3)) {
            const span = 8 >> depth;
            const [x, y, z] = place.map((v) => v * span);
            for (let k = z; k < z + span; k++) {
                for (let j = y; j < y + span; j++) {
                    const row = 8 * (j + 8 * k);
                    costs.fill(total / span ** 3, row + x, row + x + span);
                }
            }
        }
        return total;
    }
    visit(1, bytes[0], 0, [0, 0, 0]);

    const leaves = new Uint32Array(2 * found.length);
    const above = found.map((leaf) => reader(bytes, view, leaf));
    const ranges = found.map(({ at, kind, depth, place }, i) => {
        if (depth > 10) throw Error("Bricks too deep");
        leaves[2 * i] = (at | (kind << 20) | (depth << 28)) >>> 0;
        leaves[2 * i + 1] = place[0] | (place[1] << 10) | (place[2] << 20);
        // In index cells of the given size, which is counted in 64ths of the cube.
        const span = 64 / 2 ** depth;
        const reach = (0.25 * span) / Math.max(1, layouts[kind].cells);
        return (size) => [
            ...place.map((v) => Math.max(0, Math.floor((v * span - reach) / size))),
            ...place.map((v) => Math.min(64 / size, Math.ceil(((v + 1) * span + reach) / size))),
        ];
    });
    const clear = new Uint8Array(32 ** 3).fill(1);
    ranges.forEach((range, i) =>
        each(range(2), (x, y, z) => {
            const cell = x + 32 * (y + 32 * z);
            if (clear[cell] && !above[i](2 * x, 2 * y, 2 * z, 2)) clear[cell] = 0;
        }),
    );
    // Where the parts of each split cell start.
    const parts = new Uint32Array(32 ** 3);
    let entries = 32 ** 3;
    clear.forEach((yes, cell) => {
        if (!yes) parts[cell] = entries;
        if (!yes) entries += 8;
    });
    const runs = new Uint32Array(2 * entries);
    // Calls back with the entry of every cell or part that a leaf reaches.
    const visitRuns = (range, whole, part) => {
        each(range(2), (x, y, z) => {
            const cell = x + 32 * (y + 32 * z);
            if (clear[cell]) whole(cell);
        });
        each(range(1), (x, y, z) => {
            const cell = (x >> 1) + 32 * ((y >> 1) + 32 * (z >> 1));
            if (!clear[cell]) part(parts[cell] + (x & 1) + 2 * (y & 1) + 4 * (z & 1), x, y, z);
        });
    };
    const lengths = new Uint32Array(entries);
    const partClear = new Uint8Array(entries).fill(1);
    ranges.forEach((range, i) =>
        visitRuns(
            range,
            (entry) => lengths[entry]++,
            (entry, x, y, z) => {
                lengths[entry]++;
                if (partClear[entry] && !above[i](x, y, z, 1)) partClear[entry] = 0;
            },
        ),
    );
    const next = new Uint32Array(entries);
    const size = widen(clear);
    let total = 0;
    for (let entry = 0; entry < entries; entry++) {
        const split = parts[entry];
        const known = entry < 32 ** 3 ? size[entry] : partClear[entry];
        runs[2 * entry] = split || total;
        runs[2 * entry + 1] = lengths[entry] | (known << 16);
        next[entry] = total;
        total += lengths[entry];
    }
    const lists = new Uint16Array(total);
    ranges.forEach((range, i) => {
        const add = (entry) => (lists[next[entry]++] = i);
        visitRuns(range, add, add);
    });
    return { runs, lists, leaves, costs };
}

function each([x0, y0, z0, x1, y1, z1], visit) {
    for (let z = z0; z < z1; z++) {
        for (let y = y0; y < y1; y++) {
            for (let x = x0; x < x1; x++) visit(x, y, z);
        }
    }
}

// Says whether one leaf is above zero wherever it reaches into an index cell, which is
// given by its low corner and size in 64ths of the cube. It is
// linear along each axis between its samples, so its lowest value in a box is at least the
// lowest at the samples around the box. The ends of its reach are treated as samples too.
function reader(bytes, view, { at, kind, depth, place }) {
    const { cells, bits } = layouts[kind];
    const n = Math.max(1, cells);
    const span = 64 / 2 ** depth;
    const side = n + 3;
    const values = new Float64Array(side ** 3);
    const step = cells ? stepSize(bytes[at + 2]) : 0;
    const header = cells === 0 ? 2 : 3;
    const samples = 8 * (at + header + (cells === 1 ? 0 : 3));
    // The rise per cell of the brick, whose width is span / 32.
    const rise = (k) => (cells === 1 ? 0 : (view.getInt8(at + header + k) * span) / (2048 * n));
    const [a, b, c] = [rise(0), rise(1), rise(2)];
    const middle = view.getInt16(at, true) / 4096 - ((a + b + c) * n) / 2;
    const mask = (1 << bits) - 1;
    for (let z = 0, i = 0; z <= n; z++) {
        for (let y = 0; y <= n; y++) {
            for (let x = 0; x <= n; x++, i++) {
                let value = middle + a * x + b * y + c * z;
                if (cells) {
                    const bit = samples + bits * i;
                    const pair = bytes[bit >> 3] | (bytes[(bit >> 3) + 1] << 8);
                    value += step * ((pair >> (bit & 7)) & mask);
                }
                values[x + 1 + side * (y + 1 + side * (z + 1))] = value;
            }
        }
    }
    // Continue the first and last cell by a quarter, one axis at a time.
    for (const stride of [1, side, side * side]) {
        for (let i = 0; i < values.length; i++) {
            const place = Math.floor(i / stride) % side;
            const inwards = place === 0 ? stride : place === side - 1 ? -stride : 0;
            if (!inwards) continue;
            const edge = values[i + inwards];
            values[i] = edge + 0.25 * (edge - values[i + 2 * inwards]);
        }
    }
    const scale = n / span;
    const first = (v, k) => {
        const x = (v - place[k] * span) * scale;
        return x < 0 ? 0 : Math.floor(x) + 1;
    };
    const last = (v, k, size) => {
        const x = (v + size - place[k] * span) * scale;
        return x > n ? n + 2 : Math.ceil(x) + 1;
    };
    return (x, y, z, size) => {
        const x0 = first(x, 0);
        const y0 = first(y, 1);
        const x1 = last(x, 0, size);
        const y1 = last(y, 1, size);
        const z1 = last(z, 2, size);
        for (let k = first(z, 2); k <= z1; k++) {
            for (let j = y0; j <= y1; j++) {
                const row = side * (j + side * k);
                // Allow for float arithmetic on the graphics card.
                for (let i = x0; i <= x1; i++) if (values[row + i] < 1e-5) return false;
            }
        }
        return true;
    };
}

// For each cell, the distance in cells to the nearest one that is not clear, counting
// diagonal steps as one. One pass in each direction is enough. A rim of one cell around
// the grid saves tests for its edges.
function widen(clear) {
    const side = 34;
    const padded = new Uint8Array(side ** 3).fill(32);
    const inner = (x, y, z) => x + 1 + side * (y + 1 + side * (z + 1));
    const all = [0, 0, 0, 32, 32, 32];
    let cell = 0;
    each(all, (x, y, z) => (padded[inner(x, y, z)] = clear[cell++] ? 32 : 0));
    // The neighbours that come earlier in the pass.
    const steps = [];
    each([-1, -1, -1, 2, 2, 2], (x, y, z) => {
        const step = x + side * (y + side * z);
        if (step < 0) steps.push(step);
    });
    const lower = (at, way) => {
        for (const step of steps) {
            const other = padded[at + way * step] + 1;
            if (other < padded[at]) padded[at] = other;
        }
    };
    each(all, (x, y, z) => lower(inner(x, y, z), 1));
    each(all, (x, y, z) => lower(inner(31 - x, 31 - y, 31 - z), -1));
    const size = new Uint8Array(32 ** 3);
    cell = 0;
    each(all, (x, y, z) => (size[cell++] = padded[inner(x, y, z)]));
    return size;
}
