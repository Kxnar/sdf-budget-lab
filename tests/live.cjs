// Headless, no server. Route only the static Pages tree into a disposable context.
const assert = require("node:assert/strict");
const { execFileSync } = require("node:child_process");
const fs = require("node:fs");
const path = require("node:path");
const { chromium } = require("playwright-core");
const out = path.resolve(process.argv[2]);
const url = "https://example.test/sdf-budget-lab/";
const budgets = [4096, 32768, 65536, 262144];
const tolerance = 2e-6;

async function checkSolver(page) {
    // Use the production texture upload and both production GLSL decoders.
    // Encode the two float results as integers for lossless WebGL readback.
    await page.goto(url + "checks");
    await page.evaluate(async () => {
        const { renderer } = await import("./render.js");
        const canvas = document.createElement("canvas");
        const { gl, loc, upload } = await renderer(
            canvas,
            `
            uniform highp sampler2D probes;
            layout(location=0) out highp uvec4 values;
            void main() {
                vec3 p = texelFetch(probes,ivec2(gl_FragCoord.xy),0).xyz;
                values = uvec4(floatBitsToUint(adaptive(p)),floatBitsToUint(uniformGrid(p)),0u,1u);
            }`,
        );
        gl.activeTexture(gl.TEXTURE4);
        gl.bindTexture(gl.TEXTURE_2D, gl.createTexture());
        gl.texStorage2D(gl.TEXTURE_2D, 1, gl.RGBA32UI, 64, 64);
        gl.bindFramebuffer(gl.FRAMEBUFFER, gl.createFramebuffer());
        gl.framebufferTexture2D(
            gl.FRAMEBUFFER,
            gl.COLOR_ATTACHMENT0,
            gl.TEXTURE_2D,
            gl.getParameter(gl.TEXTURE_BINDING_2D),
            0,
        );
        if (gl.checkFramebufferStatus(gl.FRAMEBUFFER) !== gl.FRAMEBUFFER_COMPLETE) {
            throw Error("Incomplete integer framebuffer");
        }
        gl.uniform1i(loc("probes"), 3);
        gl.activeTexture(gl.TEXTURE3);
        gl.bindTexture(gl.TEXTURE_2D, gl.createTexture());
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
        gl.viewport(0, 0, 64, 64);
        const worker = new Worker("worker.js");
        window.compute = (id, budget) =>
            new Promise((resolve, reject) => {
                worker.onmessage = ({ data }) =>
                    data.error ? reject(Error(data.error)) : resolve(data);
                worker.onerror = reject;
                worker.postMessage({ id, budget });
            });
        window.gpu = (result, coords) => {
            upload(result);
            gl.activeTexture(gl.TEXTURE3);
            gl.texImage2D(
                gl.TEXTURE_2D,
                0,
                gl.RGBA32F,
                64,
                64,
                0,
                gl.RGBA,
                gl.FLOAT,
                new Float32Array(coords),
            );
            gl.drawArrays(gl.TRIANGLES, 0, 3);
            const pixels = new Uint32Array(4096 * 4);
            gl.readPixels(0, 0, 64, 64, gl.RGBA_INTEGER, gl.UNSIGNED_INT, pixels);
            if (gl.getError() !== gl.NO_ERROR) throw Error("WebGL readback failed");
            return Array.from(new Float32Array(pixels.buffer).filter((_, i) => i % 4 < 2));
        };
    });
    let max = 0;
    for (let id = 0; id < 5; ++id) {
        execFileSync(path.join(out, "native"), [out, String(id), ...budgets.map(String)]);
        for (const budget of budgets) {
            const key = path.join(out, id + "-" + budget);
            const raw = fs.readFileSync(key + ".points");
            const points = new Float64Array(raw.buffer, raw.byteOffset, raw.length / 8);
            assert.equal(points.length, 4096 * 6);
            const coords = Array.from(points.filter((_, i) => i % 6 < 4));
            const result = await page.evaluate(
                async ({ id, budget, coords }) => {
                    const data = await window.compute(id, budget);
                    const encode = (buffer) => {
                        const bytes = new Uint8Array(buffer);
                        let text = "";
                        for (let i = 0; i < bytes.length; i += 8192) {
                            text += String.fromCharCode(...bytes.subarray(i, i + 8192));
                        }
                        return btoa(text);
                    };
                    return {
                        field: encode(data.field),
                        grid: encode(data.grid),
                        errors: data.errors,
                        values: window.gpu(data, coords),
                    };
                },
                { id, budget, coords },
            );
            for (const kind of ["field", "grid"]) {
                const buffer = Buffer.from(result[kind], "base64");
                const native = fs.readFileSync(key + "." + kind);
                assert(
                    buffer.length <= budget && buffer.length === native.length,
                    key + " " + kind + " length",
                );
                const difference = native.findIndex((v, i) => v !== buffer[i]);
                assert.equal(
                    difference,
                    -1,
                    key + " " + kind + " first differing byte " + difference,
                );
            }
            const totals = [0, 0];
            for (let i = 0; i < 4096; i++) {
                for (let k = 0; k < 2; k++) {
                    const decoded = points[i * 6 + 4 + k];
                    const delta = Math.abs(result.values[i * 2 + k] - decoded);
                    assert(
                        Number.isFinite(result.values[i * 2 + k]) && delta <= tolerance,
                        key + " method " + k + " probe " + i + " delta " + delta,
                    );
                    max = Math.max(max, delta);
                    totals[k] += Math.abs(decoded - points[i * 6 + 3]);
                }
            }
            for (let k = 0; k < 2; k++) {
                assert(
                    Math.abs(totals[k] / 4096 - result.errors[k]) <= 1e-12,
                    key + " mean error " + k,
                );
            }
        }
        await page.evaluate(async (id) => {
            for (let step = 0; step <= 96; step++) {
                const cap = 4096 * 2 ** Math.floor(step / 16) * (1 + (step % 16) / 16);
                const { field, grid, n, leaves } = await window.compute(id, cap);
                if (
                    field.byteLength > cap ||
                    grid.byteLength > cap ||
                    grid.byteLength !== n ** 3 * 4 ||
                    field.byteLength !== 20 * leaves + (4 * (leaves - 1)) / 7 ||
                    (n + 1) ** 3 * 4 <= cap
                ) {
                    throw Error("Invalid buffer length at " + id + " / " + cap);
                }
            }
        }, id);
    }
    console.log(
        "20 native/Wasm buffer pairs identical, 485 caps, 40 MAEs, 163840 GPU values. Max delta",
        max,
    );
}

async function checkPage(page) {
    await page.addInitScript(() => {
        window.Worker = class extends Worker {
            constructor(...args) {
                super(...args);
                this.addEventListener("message", ({ data }) => {
                    if (data.field) window.latest = data;
                });
            }
        };
    });
    const ready = async () => {
        await page.waitForSelector('#stage[aria-busy="false"]');
        const result = await page.evaluate(() => {
            const { field, grid, budget, errors, ms } = window.latest;
            const shown = (id) => document.getElementById(id).textContent;
            return [
                [
                    shown("packed"),
                    shown("grid"),
                    shown("adaptiveError"),
                    shown("uniformError"),
                    shown("time"),
                ],
                [
                    field.byteLength.toLocaleString("en-US"),
                    grid.byteLength.toLocaleString("en-US"),
                    ...errors.map((e) => e.toFixed(5)),
                    ms ? ms.toFixed(1) + " ms" : "Below timer resolution",
                ],
                budget === Number(shown("amount")) * 1024 &&
                    Math.max(field.byteLength, grid.byteLength) <= budget,
                document.documentElement.scrollWidth <= innerWidth,
            ];
        });
        assert.deepEqual(result[0], result[1]);
        assert(result[2] && result[3]);
    };
    for (const [width, height] of [
        [1440, 900],
        [390, 844],
    ]) {
        await page.setViewportSize({ width, height });
        await page.goto(url);
        await ready();
        const canvas = page.locator("canvas");
        await canvas.press("ArrowLeft");
        const slider = page.locator("#budget");
        const rect = await slider.boundingBox();
        await page.mouse.move(rect.x + rect.width / 2, rect.y + rect.height / 2);
        await page.mouse.down();
        await page.mouse.move(rect.x + rect.width / 4, rect.y + rect.height / 2, { steps: 6 });
        await page.mouse.up();
        await ready();
        assert(Number(await page.textContent("#amount")) < 32);
        await slider.press("End");
        await ready();
        await page.locator("#budget").press("Home");
        await ready();
        await page.getByText("Cell cost", { exact: true }).click();
        assert(await page.locator("#legend").isVisible());
        await page.getByText("Compare", { exact: true }).click();
        const divider = page.locator("#divider");
        await divider.press("ArrowRight");
        assert.equal(await divider.getAttribute("aria-valuenow"), "52");
        const bounds = await divider.boundingBox();
        await page.mouse.move(bounds.x + 19, bounds.y + 100);
        await page.mouse.down();
        await page.mouse.move(bounds.x - 36, bounds.y + 100);
        await page.mouse.up();
        assert(Number(await divider.getAttribute("aria-valuenow")) < 50);
        await page.getByText("Orbits", { exact: true }).click();
        await ready();
        assert.equal(await page.textContent("#name"), "Orbital rings");
    }
    const obj = "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 3 2\nf 1 2 4\nf 2 3 4\nf 3 1 4\n";
    const parts = obj
        .trim()
        .split("\n")
        .map((line) => line.split(" ").slice(1).map(Number));
    const triangles = parts.slice(4).map((face) => face.map((i) => parts[i - 1]));
    const ascii =
        "solid test\n" +
        triangles
            .map(
                (face) =>
                    "facet normal 0 0 0\nouter loop\n" +
                    face.map((v) => "vertex " + v.join(" ")).join("\n") +
                    "\nendloop\nendfacet\n",
            )
            .join("") +
        "endsolid";
    const binary = Buffer.alloc(84 + 4 * 50);
    binary.writeUInt32LE(4, 80);
    triangles.forEach((face, i) =>
        face.flat().forEach((v, j) => binary.writeFloatLE(v, 96 + i * 50 + j * 4)),
    );
    const input = page.locator("#file");
    const requests = [];
    page.on("request", (r) => requests.push(r.url()));
    for (const [name, buffer, error] of [
        ["closed.obj", Buffer.from(obj), null],
        ["ascii.stl", Buffer.from(ascii), null],
        ["binary.stl", binary, null],
        ["bad.stl", Buffer.from("solid"), /Broken/],
        ["repeated.obj", Buffer.from(obj + "f 1 3 2\n"), /duplicate/],
        ["winding.obj", Buffer.from(obj.replace("1 3 2", "1 2 3")), /directions/],
        ["open.obj", Buffer.from(obj.slice(0, -8)), /Open/],
        ["large.obj", Buffer.alloc(4194305), /too large/],
    ]) {
        await input.setInputFiles({ name, buffer, mimeType: "application/octet-stream" });
        await ready();
        if (error) assert.match(await page.textContent("#error"), error);
        else assert.equal(await page.textContent("#name"), name);
    }
    assert.deepEqual(requests, []);
    await page.getByRole("link", { name: "Field explorer" }).click();
    await page.waitForSelector("#scene");
    await page.addInitScript(() => {
        HTMLCanvasElement.prototype.getContext = () => null;
    });
    await page.goto(url);
    await page.waitForSelector("#fallback a");
    console.log(
        "Both layouts, controls, OBJ, ASCII and binary STL, rejection, explorer and fallback passed.",
    );
}

async function main() {
    const browser = await chromium.launch({
        executablePath: process.env.CHROMIUM,
        args: ["--enable-unsafe-swiftshader", "--use-gl=angle", "--use-angle=swiftshader"],
    });
    try {
        const page = await browser.newPage({ reducedMotion: "reduce" });
        const errors = [];
        page.on("pageerror", (error) => errors.push(error.message));
        await page.route("**/*", (route) => {
            const target = route.request().url();
            if (!target.startsWith(url)) return route.abort();
            const pathname = target.slice(url.length);
            if (pathname === "checks")
                return route.fulfill({ contentType: "text/html", body: "<!doctype html>" });
            return route.fulfill({
                path: path.join(
                    out,
                    "site",
                    pathname,
                    pathname.endsWith("/") || !pathname ? "index.html" : "",
                ),
            });
        });
        await checkSolver(page);
        await checkPage(page);
        assert.deepEqual(errors, []);
    } finally {
        await browser.close();
    }
}
main().catch((e) => {
    console.error(e);
    process.exitCode = 1;
});
