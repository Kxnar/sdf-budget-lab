import { codecTextures, uploadField } from "./codec.js";

const vertex = `#version 300 es
void main() {
    vec2 p = vec2((gl_VertexID << 1) & 2, gl_VertexID & 2);
    gl_Position = vec4(p * 2. - 1.,0.,1.);
}`;

function program(gl, fragment) {
    const result = gl.createProgram();
    for (const [type, src] of [
        [gl.VERTEX_SHADER, vertex],
        [gl.FRAGMENT_SHADER, fragment],
    ]) {
        const shader = gl.createShader(type);
        gl.shaderSource(shader, src);
        gl.compileShader(shader);
        if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS))
            throw Error(gl.getShaderInfoLog(shader));
        gl.attachShader(result, shader);
        gl.deleteShader(shader);
    }
    gl.linkProgram(result);
    if (!gl.getProgramParameter(result, gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(result));
    return result;
}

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

async function shader(name) {
    const response = await fetch(name);
    if (!response.ok) throw Error(name);
    return response.text();
}

export async function renderer(canvas, testFragment) {
    const gl = canvas.getContext("webgl2", { antialias: false, depth: false });
    if (!gl) throw Error("WebGL 2 unavailable");
    const [common, codec, trace] = await Promise.all(
        ["field.glsl", "codec.glsl", "trace.glsl"].map(shader),
    );
    const source = "#version 300 es\nprecision highp float;\nprecision highp int;\n";
    const pass = program(gl, source + common + codec + (testFragment || trace));
    gl.useProgram(pass);
    const loc = (name) => gl.getUniformLocation(pass, name);
    gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
    const volume = gl.TEXTURE_3D;
    // The grid uses unit 0. The codec numbers its own textures from 1.
    const textures = [["grid", volume], ...codecTextures(gl)];
    textures.forEach(([name, target], unit) => {
        gl.uniform1i(loc(name), unit);
        gl.activeTexture(gl.TEXTURE0 + unit);
        gl.bindTexture(target, gl.createTexture());
        gl.texParameteri(target, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
        gl.texParameteri(target, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
    });

    function upload({ adaptive, grid }) {
        uploadField(gl, 1, adaptive.data);
        const n = grid.side;
        const pairs = withLowest(grid.data, n);
        gl.activeTexture(gl.TEXTURE0);
        gl.texImage3D(volume, 0, gl.RG8UI, n, n, n, 0, gl.RG_INTEGER, gl.UNSIGNED_BYTE, pairs);
        const range = new Float32Array(grid.data, 0, 2);
        gl.uniform2f(loc("gridRange"), range[0], range[1]);
        gl.uniform1i(loc("resolution"), n);
    }

    function draw({ yaw, tilt, view, divider, zoom, shift }, preview) {
        const scale = preview ? 0.48 : Math.min(Math.max(1.5, devicePixelRatio), 2);
        const ratio = Math.min(scale, (preview ? 280 : 1000) / canvas.clientHeight);
        const w = Math.round(canvas.clientWidth * ratio),
            h = Math.round(canvas.clientHeight * ratio);
        if (canvas.width !== w || canvas.height !== h) {
            canvas.width = w;
            canvas.height = h;
        }
        gl.viewport(0, 0, w, h);
        gl.uniform2f(loc("size"), w, h);
        gl.uniform1f(loc("zoom"), zoom);
        gl.uniform1f(loc("shift"), shift);
        gl.uniform1f(loc("divider"), divider);
        gl.uniform1i(loc("mode"), ["surface", "cost", "compare"].indexOf(view));
        gl.uniform1i(loc("preview"), preview);
        const c = Math.cos(yaw),
            s = Math.sin(yaw),
            a = Math.cos(tilt),
            b = Math.sin(tilt);
        gl.uniformMatrix3fv(loc("camera"), false, [c, 0, -s, -s * b, a, -c * b, s * a, b, c * a]);
        gl.drawArrays(gl.TRIANGLES, 0, 3);
    }
    return { gl, loc, upload, draw };
}
