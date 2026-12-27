import { codecTextures, uploadField } from "./codec.js";
import { gridTextures, uploadGrid } from "./grid.js";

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

async function shader(name) {
    const response = await fetch(name);
    if (!response.ok) throw Error(name);
    return response.text();
}

export async function renderer(canvas, testFragment) {
    const gl = canvas.getContext("webgl2", { antialias: false, depth: false });
    if (!gl) throw Error("WebGL 2 unavailable");
    const [grid, codec, trace] = await Promise.all(
        ["grid.glsl", "codec.glsl", "trace.glsl"].map(shader),
    );
    const source = "#version 300 es\nprecision highp float;\nprecision highp int;\n";
    const pass = program(gl, source + grid + codec + (testFragment || trace));
    gl.useProgram(pass);
    const loc = (name) => gl.getUniformLocation(pass, name);
    gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
    const ofGrid = gridTextures(gl);
    const textures = [...ofGrid, ...codecTextures(gl)];
    textures.forEach(([name, target], unit) => {
        gl.uniform1i(loc(name), unit);
        gl.activeTexture(gl.TEXTURE0 + unit);
        gl.bindTexture(target, gl.createTexture());
        gl.texParameteri(target, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
        gl.texParameteri(target, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
    });

    function upload({ adaptive, grid }) {
        uploadGrid(gl, loc, 0, grid);
        uploadField(gl, ofGrid.length, adaptive.data);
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
