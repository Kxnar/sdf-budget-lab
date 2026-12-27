// Put the solver's packed bytes where codec.glsl can read them. This file, that
// one and src/apps/live_codec.hpp are the only ones that know the encoding.
export const codecTextures = (gl) => [
    ["words", gl.TEXTURE_2D],
    ["indexMap", gl.TEXTURE_3D],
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
        layouts.push({ cells, bits, bytes: header + Math.ceil(((cells + 1) ** 3 * bits) / 8) });
    }
}

export function uploadField(gl, unit, buffer) {
    // One spare word, because reads of unaligned bits touch the next one.
    const height = Math.ceil((buffer.byteLength + 4) / 1024);
    const bytes = new Uint8Array(height * 1024);
    bytes.set(new Uint8Array(buffer));
    const words = new Uint32Array(bytes.buffer);
    const put = [0, gl.RED_INTEGER, gl.UNSIGNED_INT];
    gl.activeTexture(gl.TEXTURE0 + unit);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.R32UI, 256, height, ...put, words);
    const { map, costs } = survey(bytes);
    gl.activeTexture(gl.TEXTURE0 + unit + 1);
    gl.texImage3D(gl.TEXTURE_3D, 0, gl.R32UI, 32, 32, 32, ...put, map);
    gl.activeTexture(gl.TEXTURE0 + unit + 3);
    gl.texImage3D(gl.TEXTURE_3D, 0, gl.R32F, 8, 8, 8, 0, gl.RED, gl.FLOAT, costs);
    const table = new Float32Array(256 * 4);
    layouts.forEach(({ cells, bits, bytes }, i) => table.set([cells, bits, bytes], 4 * i));
    for (let i = 0; i < 256; i++) table[4 * i + 3] = 8 * 2 ** (-i / 12);
    gl.activeTexture(gl.TEXTURE0 + unit + 2);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, 256, 1, 0, gl.RGBA, gl.FLOAT, table);
}

// Visit every record once and fill two tables.
//   map    for each cell of a 32³ grid: record offset, kind and depth. Records below
//          depth five are reached from the branch stored here.
//   costs  the bytes stored for each cell of an 8³ grid. A leaf that is larger than
//          one such region is shared out evenly between the regions it covers.
export function survey(bytes) {
    const view = new DataView(bytes.buffer);
    const map = new Uint32Array(32 ** 3);
    const costs = new Float32Array(8 ** 3);
    const fill = (table, side, value, corner, span) => {
        const [x, y, z] = corner.map((v) => (v * side) / 32);
        const width = Math.max(1, (span * side) / 32);
        for (let k = z; k < z + width; k++) {
            for (let j = y; j < y + width; j++) {
                const row = side * (j + side * k);
                table.fill(value, row + x, row + x + width);
            }
        }
    };
    // Returns the bytes of the record and everything below it.
    function visit(at, kind, depth, corner) {
        const span = 32 / 2 ** depth;
        let total = layouts[kind].bytes;
        if (depth === 5 || (kind && depth < 5)) {
            fill(map, 32, (at | (kind << 20) | (depth << 28)) >>> 0, corner, span);
        }
        if (kind === 0) {
            let child = view.getUint32(at + 8, true);
            for (let c = 0; c < 8; c++) {
                const next = bytes[at + c];
                const steps = [c & 1, (c >> 1) & 1, c >> 2];
                const low = corner.map((v, k) => v + (steps[k] * span) / 2);
                total += visit(child, next, depth + 1, low);
                child += layouts[next].bytes;
            }
        }
        if (depth === 3 || (kind && depth < 3)) {
            fill(costs, 8, total / 8 ** (3 - depth), corner, span);
        }
        return total;
    }
    visit(1, bytes[0], 0, [0, 0, 0]);
    return { map, costs };
}
