// Put the solver's packed bytes where codec.glsl can read them. This file, that
// one and src/apps/live_codec.hpp are the only ones that know the encoding.
export const codecTextures = (gl) => [
    ["words", gl.TEXTURE_2D],
    ["indexMap", gl.TEXTURE_3D],
];

export function uploadField(gl, unit, buffer) {
    const height = Math.ceil(buffer.byteLength / 1024);
    const words = new Uint32Array(height * 256);
    words.set(new Uint32Array(buffer));
    const put = [0, gl.RED_INTEGER, gl.UNSIGNED_INT];
    gl.activeTexture(gl.TEXTURE0 + unit);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.R32UI, 256, height, ...put, words);
    gl.activeTexture(gl.TEXTURE0 + unit + 1);
    gl.texImage3D(gl.TEXTURE_3D, 0, gl.R32UI, 32, 32, 32, ...put, addresses(buffer));
}

// Expand only addresses. Distances and all branches below depth five stay in the
// original packed buffer. A q8 split replaces 20 bytes by 4 + 8 × 20.
function addresses(field) {
    const data = new Uint32Array(field);
    const map = new Uint32Array(32 ** 3);
    function visit(at, depth, base, span) {
        const address = data[at] >>> 2;
        const leaf = data[at] & 3;
        if (leaf && leaf !== 3) throw Error("Expected a q8 leaf");
        if (!leaf && depth < 5) {
            const start = base;
            const half = span / 2;
            for (let i = 0; i < 8; i++) {
                const stride = (i & 1) + (i & 2) * 16 + (i & 4) * 256;
                visit(address + i, depth + 1, start + stride * half, half);
            }
        }
        if (depth === 3 || (leaf && depth < 3)) {
            const splits = count(at);
            for (let z = 0; z < span; z++)
                for (let y = 0; y < span; y++) {
                    const from = base + z * 1024 + y * 32;
                    for (let x = 0; x < span; x++) map[from + x] |= splits << 19;
                }
        }
        if (!leaf && depth < 5) return;
        const value = address | ((leaf ? depth : 6) << 16);
        for (let z = 0; z < span; z++)
            for (let y = 0; y < span; y++) {
                const from = base + z * 1024 + y * 32;
                map.fill(value, from, from + span);
            }
    }
    function count(at) {
        if (data[at] & 3) return 0;
        let splits = 1;
        for (let i = 0; i < 8; i++) splits += count((data[at] >>> 2) + i);
        return splits;
    }
    visit(0, 0, 0, 32);
    return map;
}
