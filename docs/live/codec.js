// Put the solver's packed bytes where codec.glsl can read them. This file, that
// one and src/apps/live_codec.hpp are the only ones that know the encoding.
export const codecTextures = (gl) => [
    ["words", gl.TEXTURE_2D],
    ["indexMap", gl.TEXTURE_3D],
    ["layouts", gl.TEXTURE_2D],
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
    gl.activeTexture(gl.TEXTURE0 + unit + 1);
    gl.texImage3D(gl.TEXTURE_3D, 0, gl.R32UI, 32, 32, 32, ...put, addresses(bytes));
    const table = new Float32Array(256 * 4);
    layouts.forEach(({ cells, bits, bytes }, i) => table.set([cells, bits, bytes], 4 * i));
    for (let i = 0; i < 256; i++) table[4 * i + 3] = 8 * 2 ** (-i / 12);
    gl.activeTexture(gl.TEXTURE0 + unit + 2);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, 256, 1, 0, gl.RGBA, gl.FLOAT, table);
}

// For each cell of a 32³ grid: record offset, kind and depth. Records below depth
// five are reached from the branch stored here.
function addresses(bytes) {
    const view = new DataView(bytes.buffer);
    const map = new Uint32Array(32 ** 3);
    function visit(at, kind, depth, x, y, z) {
        const span = 32 >> depth;
        if (kind === 0 && depth < 5) {
            let child = view.getUint32(at + 8, true);
            for (let c = 0; c < 8; c++) {
                const half = span / 2;
                const next = bytes[at + c];
                visit(
                    child,
                    next,
                    depth + 1,
                    x + (c & 1) * half,
                    y + ((c >> 1) & 1) * half,
                    z + (c >> 2) * half,
                );
                child += layouts[next].bytes;
            }
            return;
        }
        const entry = (at | (kind << 20) | (depth << 28)) >>> 0;
        for (let k = z; k < z + span; k++) {
            for (let j = y; j < y + span; j++) {
                const row = 32 * (j + 32 * k);
                map.fill(entry, row + x, row + x + span);
            }
        }
    }
    visit(1, bytes[0], 0, 0, 0, 0);
    return map;
}
