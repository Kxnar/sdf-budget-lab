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

// Expand only addresses. Distances and all depth-six branches stay in the
// original packed buffer. A q8 split replaces 20 bytes by 4 + 8 × 20.
export function addresses(field) {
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

async function shader(name) {
    const response = await fetch(name);
    if (!response.ok) throw Error(name);
    return response.text();
}

export async function renderer(canvas, testFragment) {
    const gl = canvas.getContext("webgl2", { antialias: false, depth: false });
    if (!gl) throw Error("WebGL 2 unavailable");
    const [decode, trace] = await Promise.all([shader("field.glsl"), shader("trace.glsl")]);
    const source = "#version 300 es\nprecision highp float;\nprecision highp int;\n";
    const pass = program(gl, source + decode + (testFragment || trace));
    gl.useProgram(pass);
    const loc = (name) => gl.getUniformLocation(pass, name);
    const flat = gl.TEXTURE_2D,
        volume = gl.TEXTURE_3D;
    ["words", "indexMap", "grid"].forEach((name, i) => {
        gl.uniform1i(loc(name), i);
        const target = i ? volume : flat;
        gl.activeTexture(gl.TEXTURE0 + i);
        gl.bindTexture(target, gl.createTexture());
        gl.texParameteri(target, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
        gl.texParameteri(target, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
    });

    function upload({ field, grid, n }) {
        const height = Math.ceil(field.byteLength / 1024);
        const padded = new Uint32Array(height * 256);
        padded.set(new Uint32Array(field));
        gl.activeTexture(gl.TEXTURE0);
        gl.texImage2D(flat, 0, gl.R32UI, 256, height, 0, gl.RED_INTEGER, gl.UNSIGNED_INT, padded);
        gl.activeTexture(gl.TEXTURE1);
        gl.texImage3D(
            volume,
            0,
            gl.R32UI,
            32,
            32,
            32,
            0,
            gl.RED_INTEGER,
            gl.UNSIGNED_INT,
            addresses(field),
        );
        gl.activeTexture(gl.TEXTURE2);
        gl.texImage3D(volume, 0, gl.R32F, n, n, n, 0, gl.RED, gl.FLOAT, new Float32Array(grid));
        gl.uniform1i(loc("resolution"), n);
    }

    function draw({ yaw, tilt, mode, divider, zoom, shift }, preview) {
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
        gl.uniform1i(loc("mode"), mode);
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
