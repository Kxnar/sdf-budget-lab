// Put the grid's bytes where grid.glsl can read them.
export const gridTextures = (gl) => [["grid", gl.TEXTURE_3D]];

// Pair each grid sample with the lowest of the eight samples of its cell.
function withLowest(grid, n) {
    const samples = new Uint8Array(grid, 8);
    const lowest = Uint8Array.from(samples);
    for (const stride of [1, n, n * n]) {
        for (let i = 0; i + stride < lowest.length; i++) {
            if (lowest[i + stride] < lowest[i]) lowest[i] = lowest[i + stride];
        }
    }
    const pairs = new Uint8Array(2 * samples.length);
    for (let i = 0; i < samples.length; i++) {
        pairs[2 * i] = samples[i];
        pairs[2 * i + 1] = lowest[i];
    }
    return pairs;
}

export function uploadGrid(gl, loc, unit, { data, side }) {
    const format = [gl.RG_INTEGER, gl.UNSIGNED_BYTE, withLowest(data, side)];
    gl.activeTexture(gl.TEXTURE0 + unit);
    gl.texImage3D(gl.TEXTURE_3D, 0, gl.RG8UI, side, side, side, 0, ...format);
    gl.uniform2f(loc("gridRange"), ...new Float32Array(data, 0, 2));
    gl.uniform1i(loc("resolution"), side);
}
