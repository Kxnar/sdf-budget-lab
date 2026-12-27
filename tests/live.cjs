// Check the live page against native C++ and the recorded measurements.
// Headless, no server. Only the built site is routed into a disposable browser.
const assert = require("node:assert/strict");
const { execFile } = require("node:child_process");
const { File } = require("node:buffer");
const { promisify } = require("node:util");
const fs = require("node:fs");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright-core");

const run = promisify(execFile);
const out = path.resolve(process.argv[2]);
const site = path.join(out, "site");
const url = "https://example.test/sdf-budget-lab/";
const caps = [4, 8, 16, 32, 64, 128].map((kib) => kib * 1024);
const shapes = ["Knot", "Gear", "Orbits", "Cube", "Spring", "Ring"];
const meshId = 6;
const width = 8; // Values per point in the native .points files.
const tolerance = 2e-6; // float32 arithmetic on the GPU against double in C++
const load = (name) => import(pathToFileURL(path.join(site, name)));

// The recorded study, by shape number and cap.
function recorded() {
    const table = {};
    const [head, ...lines] = fs
        .readFileSync(path.join(__dirname, "live_measurements.csv"), "utf8")
        .trim()
        .split("\n");
    const names = head.split(",");
    for (const line of lines) {
        const row = Object.fromEntries(line.split(",").map((v, i) => [names[i], v]));
        const key = shapes.indexOf(row.shape) + "-" + row.KiB * 1024;
        table[key] ??= {};
        table[key][row.method === "Gauss q8" ? "adaptive" : "grid"] = {
            bytes: Number(row.bytes),
            kept: Number(row.inside),
            total: Number(row.total),
            near: Number(row.near_mae),
            volume: Number(row.volume_mae),
        };
    }
    assert.equal(Object.keys(table).length, 36);
    return table;
}

function torus() {
    const [n, m] = [40, 12];
    const lines = [];
    for (let i = 0; i < n; i++) {
        for (let j = 0; j < m; j++) {
            const [a, b] = [(2 * Math.PI * i) / n, (2 * Math.PI * j) / m];
            const r = 3 + 0.5 * Math.cos(b);
            lines.push(`v ${r * Math.cos(a)} ${r * Math.sin(a)} ${0.5 * Math.sin(b)}`);
        }
    }
    const at = (i, j) => (i % n) * m + (j % m) + 1;
    for (let i = 0; i < n; i++) {
        for (let j = 0; j < m; j++) {
            lines.push(`f ${at(i, j)} ${at(i + 1, j)} ${at(i + 1, j + 1)} ${at(i, j + 1)}`);
        }
    }
    return lines.join("\n");
}

// Native buffers and per-point values, at most three processes at a time.
async function native(mesh) {
    const source = fs.readFileSync(path.join(site, "mesh.js"), "utf8");
    const triangles = new Function(source + "; return triangles;")();
    const coords = await triangles(new File([mesh], "torus.obj"));
    fs.writeFileSync(path.join(out, "mesh.f64"), coords);
    const jobs = [0, 4, 6, 1, 2, 3, 5];
    const work = async () => {
        while (jobs.length) {
            const id = jobs.shift();
            await run(path.join(out, "native"), [out, String(id), ...caps.map(String)]);
        }
    };
    await Promise.all([work(), work(), work()]);
}

// Measure from the native per-point values, separately from the C++ sums.
function recompute(rows, column) {
    const count = rows.length / width;
    const sums = [0, 0];
    let kept = 0;
    for (let i = 0; i < count; i++) {
        const value = rows[width * i + column];
        if (i < 8192) sums[i < 4096 ? 0 : 1] += Math.abs(value - rows[width * i + 3]);
        else kept += value < 0;
    }
    return { volume: sums[0] / 4096, near: sums[1] / 4096, kept, total: count - 8192 };
}

// Load the production worker, textures, decoders and ray walk into a blank page.
async function prepare(page) {
    await page.goto(url + "checks");
    await page.evaluate(async () => {
        const { renderer } = await import("./render.js");
        const side = 96;

        // Draw one fragment per probe and read floats back through integers.
        async function reader(width, height, source) {
            const drawing = await renderer(document.createElement("canvas"), source);
            const { gl, loc } = drawing;
            gl.activeTexture(gl.TEXTURE9);
            const texture = gl.createTexture();
            gl.bindTexture(gl.TEXTURE_2D, texture);
            gl.texStorage2D(gl.TEXTURE_2D, 1, gl.RGBA32UI, width, height);
            gl.bindFramebuffer(gl.FRAMEBUFFER, gl.createFramebuffer());
            gl.framebufferTexture2D(
                gl.FRAMEBUFFER,
                gl.COLOR_ATTACHMENT0,
                gl.TEXTURE_2D,
                texture,
                0,
            );
            gl.activeTexture(gl.TEXTURE8);
            gl.bindTexture(gl.TEXTURE_2D, gl.createTexture());
            gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
            gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
            gl.viewport(0, 0, width, height);
            const read = () => {
                gl.drawArrays(gl.TRIANGLES, 0, 3);
                const pixels = new Uint32Array(width * height * 4);
                gl.readPixels(0, 0, width, height, gl.RGBA_INTEGER, gl.UNSIGNED_INT, pixels);
                if (gl.getError() !== gl.NO_ERROR) throw Error("WebGL readback failed");
                return Array.from(new Float32Array(pixels.buffer));
            };
            return { ...drawing, gl, loc, read };
        }

        const decoder = await reader(
            side,
            side,
            `uniform highp sampler2D probes;
            layout(location=0) out highp uvec4 values;
            void main() {
                vec3 p = texelFetch(probes, ivec2(gl_FragCoord.xy), 0).xyz;
                vec2 value = vec2(adaptive(p), uniformGrid(p));
                values = uvec4(floatBitsToUint(value), 0u, 1u);
            }`,
        );
        window.decode = (result, points) => {
            const { gl, loc, upload, read } = decoder;
            upload(result);
            gl.uniform1i(loc("probes"), 8);
            gl.activeTexture(gl.TEXTURE8);
            const data = new Float32Array(side * side * 4);
            data.set(points);
            gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, side, side, 0, gl.RGBA, gl.FLOAT, data);
            return read().slice(0, points.length);
        };

        // Compare the page's ray walk with 1,500 plain samples along each ray.
        const trace = await (await fetch("trace.glsl")).text();
        const walker = await reader(
            64,
            64,
            trace.split("void main()")[0].replace("out vec4 pixel;", "") +
                `uniform bool second;
                layout(location=0) out highp uvec4 values;
                void main() {
                    useGrid = second;
                    vec3 forward = normalize(vec3(-.42, -.61, -.67));
                    vec3 side = normalize(cross(forward, vec3(0., 1., 0.)));
                    vec2 at = (gl_FragCoord.xy / 64. - .5) * 2.;
                    vec3 origin = side * at.x + cross(side, forward) * at.y - forward * 2.;
                    vec3 inverse = 1. / forward;
                    vec3 a = (-1. - origin) * inverse, b = (1. - origin) * inverse;
                    vec3 enter = min(a, b), leave = max(a, b);
                    float start = max(enter.x, max(enter.y, enter.z));
                    float end = min(leave.x, min(leave.y, leave.z));
                    vec3 face;
                    float hit = -1.;
                    if (start < end) hit = walk(origin, forward, inverse, start, end, face);
                    // The lowest value found before the hit, and the value just after it.
                    float before = 1., after = -1.;
                    if (start < end) {
                        float stop = hit < 0. ? end : hit;
                        for (int i = 0; i < 1500; ++i) {
                            float t = mix(start, end, (float(i) + .5) / 1500.);
                            if (t < stop - 1e-5) before = min(before, field(origin + forward * t));
                        }
                        if (hit >= 0.) after = field(origin + forward * (hit + 1e-5));
                    }
                    values = uvec4(floatBitsToUint(hit), floatBitsToUint(before),
                                   floatBitsToUint(after), 1u);
                }`,
        );
        window.walk = (result, grid) => {
            walker.upload(result);
            walker.gl.uniform1i(walker.loc("second"), grid);
            return walker.read();
        };

        const worker = new Worker("worker.js");
        window.compute = (id, budget, mesh) =>
            new Promise((resolve, reject) => {
                worker.onerror = (e) => reject(Error(e.message));
                worker.onmessage = ({ data }) => {
                    if (data.type === "error") reject(Error(data.message));
                    if (data.type === "result") resolve(data);
                };
                const file = mesh && new File([mesh], "torus.obj");
                worker.postMessage({ id, budget, file });
            });
        window.encode = (buffer) => {
            const bytes = new Uint8Array(buffer);
            let text = "";
            for (let i = 0; i < bytes.length; i += 8192) {
                text += String.fromCharCode(...bytes.subarray(i, i + 8192));
            }
            return btoa(text);
        };
    });
}

async function checkSolver(page, study, mesh, ready) {
    await prepare(page);
    const count = { buffers: 0, measures: 0, values: 0, caps: 0, rays: 0 };
    let worst = 0;
    const fits = [];
    for (let id = 0; id <= meshId; id++) {
        const first = await page.evaluate(
            ([id, budget, mesh]) => window.compute(id, budget, mesh),
            [id, caps[0], id === meshId ? mesh : undefined],
        );
        fits.push(Math.round(first.fitMs));
        await ready;
        for (const cap of caps) {
            const key = id + "-" + cap;
            const raw = fs.readFileSync(path.join(out, key + ".points"));
            const rows = new Float64Array(raw.length / 8);
            Buffer.from(rows.buffer).set(raw);
            const points = [];
            for (let i = 0; i < rows.length; i += width) points.push(...rows.slice(i, i + 3), 0);
            const result = await page.evaluate(
                async ([id, cap, points]) => {
                    const r = await window.compute(id, cap);
                    const values = window.decode(r, points);
                    for (const m of [r.adaptive, r.grid]) m.data = window.encode(m.data);
                    return { ...r, values };
                },
                [id, cap, points],
            );
            ["adaptive", "grid"].forEach((method, k) => {
                const label = `${key} ${method}`;
                const m = result[method];
                const bytes = Buffer.from(m.data, "base64");
                const reference = fs.readFileSync(path.join(out, key + [".field", ".grid"][k]));
                assert(bytes.length <= cap && bytes.length === m.bytes, label + " size");
                assert.equal(bytes.length, reference.length, label + " length");
                const at = reference.findIndex((v, i) => v !== bytes[i]);
                assert.equal(at, -1, label + " first differing byte");
                count.buffers++;

                const native = recompute(rows, 4 + k);
                assert.equal(result.total, native.total, label + " centre points");
                assert.equal(m.kept, native.total ? native.kept : null, label + " kept");
                for (const measure of ["near", "volume"]) {
                    assert(Math.abs(m[measure] - native[measure]) <= 1e-12, `${label} ${measure}`);
                    count.measures++;
                }
                const old = study[key]?.[method];
                assert(old || id === meshId);
                if (old) {
                    assert.equal(m.bytes, old.bytes, label + " recorded bytes");
                    assert.equal(m.kept, old.kept, label + " recorded kept");
                    assert.equal(result.total, old.total, label + " recorded total");
                    for (const measure of ["near", "volume"]) {
                        const delta = Math.abs(m[measure] - old[measure]);
                        assert(delta <= 1e-12, `${label} recorded ${measure} ${delta}`);
                    }
                }
                for (let i = 0; i < rows.length / width; i++) {
                    const delta = Math.abs(result.values[4 * i + k] - rows[width * i + 6 + k]);
                    assert(delta <= tolerance, `${label} GPU point ${i} delta ${delta}`);
                    worst = Math.max(worst, delta);
                    count.values++;
                }
            });
        }
        await page.evaluate(async (id) => {
            const { budgetAt, stepAt, steps } = await import("./objects.js");
            for (let step = 0; step <= steps; step++) {
                const cap = budgetAt(step);
                const { adaptive, grid } = await window.compute(id, cap);
                const { side } = grid;
                const packed = 20 * adaptive.cells + (4 * (adaptive.cells - 1)) / 7;
                if (
                    stepAt(cap) !== step ||
                    adaptive.data.byteLength > cap ||
                    grid.data.byteLength > cap ||
                    adaptive.data.byteLength !== packed ||
                    grid.data.byteLength !== side ** 3 + 8 ||
                    (side + 1) ** 3 + 8 <= cap
                ) {
                    throw Error(`Invalid size for object ${id} at ${cap}`);
                }
            }
        }, id);
        count.caps += 81;
        if ([1, 2, 5].includes(id)) {
            for (const cap of [8192, 32768]) {
                for (const grid of [false, true]) {
                    const rays = await page.evaluate(
                        async ([id, cap, grid]) => window.walk(await window.compute(id, cap), grid),
                        [id, cap, grid],
                    );
                    let hits = 0;
                    for (let i = 0; i < rays.length; i += 4) {
                        const [hit, before, after] = rays.slice(i, i + 3);
                        const label = `${id}-${cap} ${grid ? "grid" : "solver"} ray ${i / 4}`;
                        assert(before >= -1e-5, `${label} passed through ${before}`);
                        assert(after <= 1e-5, `${label} stopped early at ${after}`);
                        hits += hit >= 0;
                        count.rays++;
                    }
                    const lost = id === 5 && cap === 8192 && grid;
                    assert(lost ? hits === 0 : hits > 20, `${id}-${cap} ${grid} hits ${hits}`);
                }
            }
        }
    }
    console.log(
        `Native and browser agree on ${count.buffers} buffers and ${count.measures} errors. ` +
            `72 match the recorded study.\n` +
            `${count.caps} budgets respected. ${count.values} GPU values within ${worst}.\n` +
            `${count.rays} rays match dense sampling. Fits took ${fits.join(", ")} ms.`,
    );
}

async function checkWords(study) {
    const { headline, errors, winners } = await load("describe.js");
    const { objects } = await load("objects.js");
    const html = fs.readFileSync(path.join(site, "index.html"), "utf8").replace(/\s+/g, " ");
    const result = (id, cap) => {
        const row = study[id + "-" + cap];
        return { budget: cap, total: row.grid.total, ...row };
    };
    assert.equal(
        headline(result(5, 8192), objects.ring.thin),
        "At 8 KiB the solver keeps all of the ring and the plain grid keeps none.",
    );
    assert.match(errors(result(0, 8192)), /^The grid has the lower error, near/);
    // The fixed sentences on the page must stay true of the recorded study.
    const wins = Object.keys(study).map((key) => [key[0], winners(result(...key.split("-")))]);
    assert(wins.every(([, w]) => w.volume === "grid"));
    assert(html.includes("lower whole-volume error in all 36 measured cases"));
    const near = shapes.filter((_, id) =>
        wins.every(([shape, w]) => shape !== String(id) || w.near === "grid"),
    );
    assert.deepEqual(near, ["Knot", "Cube"]);
    assert(html.includes("On the knot and the cube it also had the lower near-surface error"));
}

async function checkPage(page, study) {
    const { values } = await load("describe.js");
    const { objects, stepAt } = await load("objects.js");
    await page.addInitScript(() => {
        window.Worker = class extends Worker {
            constructor(...args) {
                super(...args);
                this.addEventListener("message", ({ data }) => {
                    if (data.type === "result") window.latest = data;
                });
            }
        };
    });
    const settled = () => page.waitForSelector("html[data-state=ready]", { timeout: 60000 });
    const text = (name) => page.locator(`[data-value="${name}"]`).first().textContent();
    const ready = async () => {
        await settled();
        const [size, shown, fits] = await page.evaluate(() => {
            const { budget, adaptive, grid } = window.latest;
            const value = (name) => document.querySelector(`[data-value="${name}"]`).textContent;
            return [
                [adaptive.bytes, grid.bytes].map((v) => v.toLocaleString("en-US")),
                [value("adaptive.bytes"), value("grid.bytes")],
                budget === Number(value("budget")) * 1024 &&
                    Math.max(adaptive.bytes, grid.bytes) <= budget &&
                    document.documentElement.scrollWidth <= innerWidth,
            ];
        });
        assert.deepEqual(shown, size);
        assert(fits, "budget, size or page width");
    };
    const setBudget = async (cap) => {
        await page.locator("#budget").fill(String(stepAt(cap)));
        await ready();
    };
    for (const [across, height] of [
        [1440, 900],
        [390, 844],
    ]) {
        await page.setViewportSize({ width: across, height });
        await page.goto(url);
        await ready();
        assert.equal(await text("budget"), "8");
        assert.equal(await text("name"), "Thin ring");
        assert.equal(await page.getAttribute("html", "data-view"), "compare");
        assert(await page.locator("#divider").isVisible());
        assert.equal(
            await text("headline"),
            "At 8 KiB the solver keeps all of the ring and the plain grid keeps none.",
        );
        const canvas = page.locator("#canvas");
        await canvas.press("ArrowLeft");
        const slider = page.locator("#budget");
        await slider.scrollIntoViewIfNeeded();
        const rect = await slider.boundingBox();
        await page.mouse.move(rect.x + rect.width / 5, rect.y + rect.height / 2);
        await page.mouse.down();
        await page.mouse.move(rect.x + rect.width / 2, rect.y + rect.height / 2, { steps: 6 });
        await page.mouse.up();
        await ready();
        assert(Number(await text("budget")) > 16);
        await slider.press("End");
        await ready();
        assert.equal(await text("budget"), "128");
        await slider.press("Home");
        await ready();
        assert.equal(await text("budget"), "4");
        const divider = page.locator("#divider");
        await divider.press("ArrowRight");
        assert.equal(await divider.getAttribute("aria-valuenow"), "52");
        await divider.scrollIntoViewIfNeeded();
        const bounds = await divider.boundingBox();
        await page.mouse.move(bounds.x + 19, bounds.y + 60);
        await page.mouse.down();
        await page.mouse.move(bounds.x - 36, bounds.y + 60);
        await page.mouse.up();
        assert(Number(await divider.getAttribute("aria-valuenow")) < 50);
        await page.click("button[data-view=cost]");
        assert(await page.locator("#legend").isVisible());
        assert(!(await divider.isVisible()));
        await page.click("button[data-view=surface]");
        if (across < 1000) continue;
        // Every recorded case is reachable, and the page shows its numbers.
        for (const [key, object] of Object.entries(objects)) {
            await page.click(`[data-object=${key}]`);
            await page.waitForFunction((id) => window.latest.id === id, object.id);
            for (const cap of caps) {
                await setBudget(cap);
                const old = study[object.id + "-" + cap];
                const expected = values(
                    {
                        budget: cap,
                        total: old.grid.total,
                        allocateMs: 0,
                        adaptive: { ...old.adaptive, cells: 0 },
                        grid: { ...old.grid, side: 0 },
                    },
                    object,
                    0,
                );
                for (const name of ["headline", "errors", "name"]) {
                    assert.equal(await text(name), expected[name], key + " " + cap);
                }
                for (const method of ["adaptive", "grid"]) {
                    for (const measure of ["bytes", "kept", "near", "volume"]) {
                        const name = method + "." + measure;
                        assert.equal(await text(name), expected[name], `${key} ${cap} ${name}`);
                    }
                }
            }
        }
    }
    await checkImports(page, ready, text);
    await page.getByRole("link", { name: "Field explorer" }).click();
    await page.waitForSelector("#scene");
    await page.addInitScript(() => {
        HTMLCanvasElement.prototype.getContext = () => null;
    });
    await page.goto(url);
    await page.waitForSelector("html[data-state=unsupported] #fallback a");
    console.log(
        "Both layouts, 36 recorded cases on the page, controls, imports, explorer and fallback passed.",
    );
}

async function checkImports(page, ready, text) {
    const obj = "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 3 2\nf 1 2 4\nf 2 3 4\nf 3 1 4\n";
    const parts = obj
        .trim()
        .split("\n")
        .map((line) => line.split(" ").slice(1).map(Number));
    const triangles = parts.slice(4).map((face) => face.map((i) => parts[i - 1]));
    const facet = (face) =>
        "facet normal 0 0 0\nouter loop\n" +
        face.map((v) => "vertex " + v.join(" ")).join("\n") +
        "\nendloop\nendfacet\n";
    const ascii = "solid test\n" + triangles.map(facet).join("") + "endsolid";
    const binary = Buffer.alloc(84 + 4 * 50);
    binary.writeUInt32LE(4, 80);
    triangles.forEach((face, i) =>
        face.flat().forEach((v, j) => binary.writeFloatLE(v, 96 + i * 50 + j * 4)),
    );
    const requests = [];
    page.on("request", (r) => requests.push(r.url()));
    let last;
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
        await page
            .locator("#file")
            .setInputFiles({ name, buffer, mimeType: "application/octet-stream" });
        if (error) await page.locator("#error").filter({ hasText: error }).waitFor();
        else last = name;
        await ready();
        assert.equal(await text("name"), last);
        // Nothing is claimed about thin parts that nobody has marked.
        assert(!(await page.locator("tr[data-thin-only]").isVisible()));
        assert.doesNotMatch(await text("headline"), /keep/);
        assert.match(await text("adaptive.near"), /^0\.\d{5}$/);
    }
    assert.deepEqual(requests, []);
    await page.click("[data-object=ring]");
    await ready();
    assert(await page.locator("tr[data-thin-only]").isVisible());
}

async function open(browser, errors) {
    const context = await browser.newContext({ reducedMotion: "reduce" });
    const page = await context.newPage();
    page.on("pageerror", (error) => errors.push(error.message));
    await page.route("**/*", (route) => {
        const target = route.request().url();
        if (!target.startsWith(url)) return route.abort();
        let name = target.slice(url.length);
        if (name === "checks") {
            return route.fulfill({ contentType: "text/html", body: "<!doctype html>" });
        }
        if (!name || name.endsWith("/")) name += "index.html";
        return route.fulfill({ path: path.join(site, name) });
    });
    return page;
}

async function main() {
    const study = recorded();
    const mesh = torus();
    const browser = await chromium.launch({
        executablePath: process.env.CHROMIUM,
        args: ["--enable-unsafe-swiftshader", "--use-gl=angle", "--use-angle=swiftshader"],
    });
    try {
        const errors = [];
        await checkWords(study);
        const [solver, page] = [await open(browser, errors), await open(browser, errors)];
        const references = native(mesh);
        await Promise.all([
            checkSolver(solver, study, mesh, references),
            checkPage(page, study),
            references,
        ]);
        assert.deepEqual(errors, []);
    } finally {
        await browser.close();
    }
}
main().catch((e) => {
    console.error(e);
    process.exitCode = 1;
});
