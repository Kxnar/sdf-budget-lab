import { codecTextures, uploadField } from "./codec.js";
import { gridTextures, uploadGrid } from "./grid.js";
import { pacer } from "./pace.js";
import { ready, tablesOf } from "./tables.js";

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

// Adding ?slow=8 to the address makes the graphics card draw everything eight times. This
// shows what the page does on a slower device.
const slowness = Math.max(1, Number(new URLSearchParams(location.search).get("slow")) || 1);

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

    // Pictures are drawn here first and then copied to the canvas at its own size.
    const sheet = { frame: gl.createFramebuffer(), texture: gl.createTexture(), size: [0, 0] };

    function prepareSheet([width, height]) {
        if (sheet.size[0] <= width || sheet.size[1] <= height) {
            // One spare row and column, see below.
            sheet.size = [width + 1, height + 1];
            gl.activeTexture(gl.TEXTURE0 + textures.length);
            gl.bindTexture(gl.TEXTURE_2D, sheet.texture);
            const format = [gl.RGBA, gl.UNSIGNED_BYTE, null];
            gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, ...sheet.size, 0, ...format);
            gl.bindFramebuffer(gl.FRAMEBUFFER, sheet.frame);
            const target = [gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, sheet.texture, 0];
            gl.framebufferTexture2D(gl.FRAMEBUFFER, ...target);
        }
        gl.bindFramebuffer(gl.FRAMEBUFFER, sheet.frame);
    }

    // The sharp picture: up to twice the page's pixels, and at most 1,000 rows.
    function fullSize() {
        const { clientWidth, clientHeight } = canvas;
        const scale = Math.min(Math.max(1.5, devicePixelRatio), 2, 1000 / clientHeight);
        return [clientWidth, clientHeight].map((length) => Math.max(1, Math.round(length * scale)));
    }

    function paint({ yaw, tilt, view, divider, zoom, shift }, [w, h], from, to, quick) {
        prepareSheet([w, h]);
        gl.viewport(0, 0, w, h);
        gl.enable(gl.SCISSOR_TEST);
        gl.uniform2f(loc("size"), w, h);
        gl.uniform1f(loc("zoom"), zoom);
        gl.uniform1f(loc("shift"), shift);
        gl.uniform1f(loc("divider"), divider);
        gl.uniform1i(loc("mode"), ["surface", "cost", "compare"].indexOf(view));
        gl.uniform1i(loc("preview"), quick);
        const c = Math.cos(yaw),
            s = Math.sin(yaw),
            a = Math.cos(tilt),
            b = Math.sin(tilt);
        gl.uniformMatrix3fv(loc("camera"), false, [c, 0, -s, -s * b, a, -c * b, s * a, b, c * a]);
        gl.scissor(0, from, w, to - from);
        for (let i = 0; i < slowness; i++) gl.drawArrays(gl.TRIANGLES, 0, 3);
        gl.disable(gl.SCISSOR_TEST);
    }

    function present([w, h], sharp) {
        const [width, height] = fullSize();
        if (canvas.width !== width || canvas.height !== height) {
            canvas.width = width;
            canvas.height = height;
        }
        // Enlarging also reads one pixel beyond the picture, which must be empty.
        gl.bindFramebuffer(gl.FRAMEBUFFER, sheet.frame);
        gl.enable(gl.SCISSOR_TEST);
        for (const strip of [
            [w, 0, 1, h + 1],
            [0, h, w, 1],
        ]) {
            gl.scissor(...strip);
            gl.clear(gl.COLOR_BUFFER_BIT);
        }
        gl.disable(gl.SCISSOR_TEST);
        gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER, null);
        const filter = w === width ? gl.NEAREST : gl.LINEAR;
        gl.blitFramebuffer(0, 0, w, h, 0, 0, width, height, gl.COLOR_BUFFER_BIT, filter);
        canvas.dataset.detail = sharp ? "sharp" : `${w}x${h}`;
    }

    // Resolves when the graphics card has finished, without holding up the page.
    function finished() {
        const fence = gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE, 0);
        gl.flush();
        return new Promise((resolve) => {
            const look = () => {
                const waiting = fence && !gl.isContextLost();
                if (waiting && gl.getSyncParameter(fence, gl.SYNC_STATUS) !== gl.SIGNALED) {
                    return setTimeout(look, 1);
                }
                gl.deleteSync(fence);
                resolve();
            };
            setTimeout(look);
        });
    }

    const pace = pacer({ size: fullSize, paint, present, finished });

    let newest = null; // The result to show.
    let held = null; // A drawing that waits for it.
    let loading = true;

    // Put both fields on the graphics card, at once if the tables are ready. Until then the
    // last picture stays.
    async function upload(result) {
        const { adaptive, grid } = (newest = result);
        loading = true;
        const tables = ready(adaptive.data) ?? (await tablesOf(adaptive.data));
        if (newest !== result) return;
        uploadGrid(gl, loc, 0, grid);
        uploadField(gl, ofGrid.length, adaptive.data, tables);
        pace.forget();
        loading = false;
        if (held) pace.draw(...held);
        held = null;
    }

    function draw(view, quick) {
        if (loading) held = [view, quick];
        else pace.draw(view, quick);
    }

    // Draws the sharp picture at once, for scripts that read it back.
    function still(view) {
        const size = fullSize();
        paint(view, size, 0, size[1], false);
        present(size, true);
    }
    return { gl, loc, upload, still, draw };
}
