// Check the live page and its field files against native C++ and the recorded measurements.
// Headless, no server. Only the built site is routed into a disposable browser.
const assert = require("node:assert/strict");
const { execFile } = require("node:child_process");
const { File } = require("node:buffer");
const { createHash } = require("node:crypto");
const { promisify } = require("node:util");
const fs = require("node:fs");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright-core");

const run = promisify(execFile);
const out = path.resolve(process.argv[2]);
const site = path.join(out, "site");
const url = "https://example.test/sdf-budget-lab/";
const names = ["knot", "gear", "orbits", "cube", "spring", "ring"]; // By shape number.
const methods = ["adaptive", "grid", "plain", "smooth"];
const meshId = 6;
const width = 9; // Values per point in the native .points files.
const tolerance = 2e-6; // float32 arithmetic on the GPU against double in C++
const load = (name) => import(pathToFileURL(path.join(site, name)));

const read = (name) => fs.readFileSync(path.join(__dirname, name), "utf8").trim().split("\n");

// The general claim on the page and in the README, from the rows of the brick study.
function checkClaim(says) {
    const near = new Map();
    for (const part of ["cells.csv", "development/cells.csv"]) {
        for (const row of rowsOf("../docs/brick-continuous/follow-up/" + part)) {
            const key = `${row.shape} ${row.kib}`;
            near.set(key, { ...near.get(key), [row.method]: Number(row.near_mean), ...row });
        }
    }
    const cases = [...near.values()].map((c) => ({
        ...c,
        ratio: c.brick_read_blended / c.refit_cubic_grid_q8,
    }));
    cases.sort((a, b) => a.ratio - b.ratio);
    const lost = cases.filter((c) => c.ratio >= 1);
    const middle = (cases[cases.length / 2 - 1].ratio + cases[cases.length / 2].ratio) / 2;
    const cut = Math.round(100 * (1 - middle));
    const worst = cases.at(-1);
    assert.equal(new Set(cases.map((c) => c.shape)).size, 42);
    assert.deepEqual([worst.shape, worst.kib, worst.ratio.toFixed(1)], ["Orbits", "4", "2.0"]);
    assert(lost.every((c) => c.kib <= 32));
    const count = `${cases.length - lost.length} of ${cases.length} cases, by`;
    says(`${count} ${cut}% at the median.`);
    says(`The grid was lower in the other ${lost.length}, all at 32 KiB or less.`);
    const readme = read("../README.md").join(" ");
    assert(readme.includes(`${count} a median of ${cut}%.`), "README claim");
    assert(readme.includes(`lower error in the other ${lost.length}, all at 32 KiB`), "README");
}

function rowsOf(name) {
    const [head, ...lines] = read(name);
    const columns = head.split(",");
    return lines.map((line) => {
        const cells = line.split(",");
        return Object.fromEntries(columns.map((column, i) => [column, cells[i]]));
    });
}

// The torus uses hypot twice. Last-bit differences between glibc 2.43 and
// 2.44 affect the iterative cubic refit at these three sizes. Round each
// observed absolute difference up to one significant digit in field units.
const ringRefitTolerance = {
    4: { near: 4e-7, volume: 1e-6 },
    6: { near: 1e-8, volume: 2e-8 },
    8: { near: 4e-7, volume: 2e-7 },
};

// The field files as the page reads them: results by budget for each shape number.
async function shipped() {
    const { parseFields } = await load("fields.js");
    return names.map((name) => {
        const file = fs.readFileSync(path.join(site, "fields", name + ".bin"));
        return parseFields(new Uint8Array(file).buffer);
    });
}

// The files are not in Git, so tests/live_measurements.csv records what a native
// build must produce: every measurement, and a hash of each payload.
function checkRecord(files) {
    const columns =
        "object,KiB,method,bytes,parts,kept,total,pieces,original_pieces,near,volume,sha256";
    const fresh = [];
    files.forEach((results, id) => {
        for (const [budget, record] of results) {
            for (const method of methods) {
                const { bytes, leaves, side, kept, near, volume, data } = record[method];
                const hash =
                    data && createHash("sha256").update(new Uint8Array(data)).digest("hex");
                const cells = [names[id], budget / 1024, method, bytes, leaves ?? side, kept];
                const { original, [method]: pieces } = record.pieces;
                const counts = [record.total, pieces ?? "", original];
                fresh.push([...cells, ...counts, near, volume, hash ?? ""].join(","));
            }
        }
    });
    const made = path.join(out, "live_measurements.csv");
    fs.writeFileSync(made, [columns, ...fresh, ""].join("\n"));
    const recorded = rowsOf("live_measurements.csv");
    assert.equal(fresh.length, recorded.length, "recorded rows, see " + made);
    fresh.forEach((line, i) => {
        const cells = line.split(",");
        columns.split(",").forEach((column, k) => {
            const label = `${cells.slice(0, 3).join(" ")} ${column}, see ${made}`;
            const old = recorded[i][column];
            if (column === "near" || column === "volume") {
                const { object, method, KiB } = recorded[i];
                const limit =
                    object === "ring" && method === "smooth"
                        ? ringRefitTolerance[KiB]?.[column] ?? 1e-12
                        : 1e-12;
                assert(Math.abs(cells[k] - old) <= limit, label);
            } else {
                assert.equal(cells[k], old, label);
            }
        });
    });
    // The same records again, from the CSV alone.
    const study = names.map(() => new Map());
    for (const row of recorded) {
        const results = study[names.indexOf(row.object)];
        const budget = row.KiB * 1024;
        if (!results.has(budget)) results.set(budget, { budget, total: Number(row.total) });
        results.get(budget).pieces ??= {
            original: Number(row.original_pieces),
        };
        if (row.pieces) results.get(budget).pieces[row.method] = Number(row.pieces);
        const parts = Number(row.parts);
        results.get(budget)[row.method] = {
            bytes: Number(row.bytes),
            kept: Number(row.kept),
            near: Number(row.near),
            volume: Number(row.volume),
            ...(row.method === "adaptive" ? { leaves: parts } : { side: parts }),
        };
    }
    // A numerical tolerance must never change a win, loss or tie. The page
    // test also compares every displayed number with the recorded text.
    for (const [id, cases] of study.entries()) {
        for (const [budget, expected] of cases) {
            const actual = files[id].get(budget);
            for (const column of ["near", "volume"]) {
                for (const method of ["adaptive", "grid", "plain"]) {
                    const rank = (r) => Math.sign(r.smooth[column] - r[method][column]);
                    const label = `${names[id]} ${budget} ${column} vs ${method}`;
                    assert.equal(rank(actual), rank(expected), label);
                }
            }
        }
    }
    return study;
}

// What the page says about leaves without samples and about the size of the GPU index.
async function checkIndex(says) {
    const { survey } = await load("codec.js");
    const sizes = [];
    for (const [id, results] of (await shipped()).entries()) {
        for (const [budget, { adaptive }] of results) {
            const tables = survey(new Uint8Array(adaptive.data));
            const bytes = Object.values(tables).reduce((sum, t) => sum + t.byteLength, 0);
            sizes.push(bytes / 2 ** 20);
            if (names[id] !== "cube" || budget !== 32768) continue;
            const kinds = tables.leaves.filter((_, i) => i % 2 === 0).map((v) => (v >>> 20) & 255);
            const planes = kinds.filter((kind) => kind === 1).length;
            const count = kinds.length.toLocaleString("en-US");
            says(`In the cube at 32 KiB, ${planes} of the ${count} leaves do.`);
        }
    }
    const [low, high] = [Math.min(...sizes), Math.max(...sizes)].map((size) => size.toFixed(1));
    says(`The GPU index alone takes ${low} to ${high} MiB in the ${sizes.length} saved cases.`);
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

const meshModule = () => {
    const source = fs.readFileSync(path.join(site, "mesh.js"), "utf8");
    return new Function(source + "; return triangles;")();
};

// Decode the payloads natively at every measurement point.
async function decodeNatively(id, results) {
    for (const [budget, { adaptive, grid }] of results) {
        const base = path.join(out, `${id}-${budget}`);
        fs.writeFileSync(base + ".field", new Uint8Array(adaptive.data));
        fs.writeFileSync(base + ".grid", new Uint8Array(grid.data));
    }
    await run(path.join(out, "native"), [out, String(id), ...[...results.keys()].map(String)]);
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
    return {
        volume: sums[0] / 4096,
        near: sums[1] / 4096,
        kept,
        total: count - 8192,
    };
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
        window.setPoints = (points) => {
            const { gl, loc } = decoder;
            gl.uniform1i(loc("probes"), 8);
            gl.activeTexture(gl.TEXTURE8);
            const data = new Float32Array(side * side * 4);
            data.set(points);
            gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, side, side, 0, gl.RGBA, gl.FLOAT, data);
        };
        window.decode = async (id, budget) => {
            await decoder.upload(window.results[id].get(budget));
            return decoder.read();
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
                    float hit = -1.;
                    if (start < end) hit = walk(origin, forward, inverse, start, end);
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
        window.walk = async (id, budget, grid) => {
            await walker.upload(window.results[id].get(budget));
            walker.gl.uniform1i(walker.loc("second"), grid);
            return walker.read();
        };

        // Results by shape number, loaded or fitted the way the page does it.
        window.results = {};
        const { loadFields } = await import("./fields.js");
        window.loadShape = async (id, name) => void (window.results[id] = await loadFields(name));
        window.fitMesh = async (id, mesh) => {
            const { budgets } = await import("./objects.js");
            const results = (window.results[id] = new Map());
            const worker = new Worker("worker.js");
            const file = new File([mesh], "torus.obj");
            worker.postMessage({
                file,
                budgets: [...budgets],
                budget: budgets[3],
            });
            await new Promise((resolve, reject) => {
                worker.onerror = (e) => reject(Error(e.message));
                worker.onmessage = ({ data }) => {
                    if (data.type === "error") reject(Error(data.message));
                    if (data.type !== "result") return;
                    if (!results.size && data.budget !== budgets[3]) reject(Error("Wrong order"));
                    results.set(data.budget, data);
                    if (results.size === budgets.length) resolve();
                };
            });
            worker.terminate();
            return [...results.values()].map(({ adaptive, grid, ...rest }) => ({
                ...rest,
                adaptive: { ...adaptive, data: window.encode(adaptive.data) },
                grid: { ...grid, data: window.encode(grid.data) },
            }));
        };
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

async function checkFields(page, files, mesh) {
    const { budgets } = await load("objects.js");
    await prepare(page);
    const count = { payloads: 0, measures: 0, values: 0, rays: 0 };
    let worst = 0;

    async function check(id, results) {
        const read = (budget) => {
            const raw = fs.readFileSync(path.join(out, `${id}-${budget}.points`));
            return new Float64Array(new Uint8Array(raw).buffer);
        };
        assert.deepEqual(
            [...results.keys()].sort((a, b) => a - b),
            budgets,
        );
        const first = read(budgets[0]);
        const points = [];
        for (let i = 0; i < first.length; i += width) points.push(...first.slice(i, i + 3), 0);
        await page.evaluate((points) => window.setPoints(points), points);
        for (const [budget, record] of results) {
            const key = `${id}-${budget}`;
            const rows = read(budget);
            const { side } = record.grid;
            assert.equal(record.budget, budget);
            assert.equal(record.grid.bytes, side ** 3 + 8, key);
            assert((side + 1) ** 3 + 8 > budget, key + " has room for a larger grid");
            // The refitted cubic grid is only measured, and not for the mesh. It has no payload to
            // decode.
            if (id !== meshId) {
                assert.equal(record.smooth.side, side, key + " cubic grid");
                assert.equal(record.smooth.bytes, record.grid.bytes, key + " cubic grid");
            }
            methods.slice(0, 3).forEach((method, k) => {
                const m = record[method];
                const native = recompute(rows, 4 + k);
                assert(m.bytes <= budget, `${key} ${method} size`);
                assert.equal(record.total, native.total, key + " points");
                assert.equal(m.kept, native.kept, `${key} ${method} kept`);
                for (const measure of ["near", "volume"]) {
                    const delta = Math.abs(m[measure] - native[measure]);
                    assert(delta <= 1e-12, `${key} ${method} ${measure} ${delta}`);
                    count.measures++;
                }
            });
            const values = await page.evaluate((args) => window.decode(...args), [id, budget]);
            for (let i = 0; i < rows.length / width; i++) {
                for (const k of [0, 1]) {
                    const delta = Math.abs(values[4 * i + k] - rows[width * i + 7 + k]);
                    assert(delta <= tolerance, `${key} ${methods[k]} GPU point ${i} ${delta}`);
                    worst = Math.max(worst, delta);
                    count.values++;
                }
            }
            count.payloads += 2;
        }
        if (![1, 2, 5].includes(id)) return;
        for (const budget of [8192, 32768]) {
            for (const grid of [false, true]) {
                const rays = await page.evaluate(
                    (args) => window.walk(...args),
                    [id, budget, grid],
                );
                let hits = 0;
                for (let i = 0; i < rays.length; i += 4) {
                    const [hit, before, after] = rays.slice(i, i + 3);
                    const label = `${id}-${budget} ${grid ? "grid" : "solver"} ray ${i / 4}`;
                    assert(before >= -1e-5, `${label} passed through ${before}`);
                    assert(after <= 1e-5, `${label} stopped early at ${after}`);
                    hits += hit >= 0;
                    count.rays++;
                }
                assert(hits > 20, `${id}-${budget} ${grid} hits ${hits}`);
            }
        }
    }

    // The mesh takes longest, so its worker runs beside the other checks.
    const fitted = page.evaluate((args) => window.fitMesh(...args), [meshId, mesh]);
    fitted.catch(() => {}); // Reported below, after an earlier failure.
    for (const id of files.keys()) {
        await decodeNatively(id, files[id]);
        await page.evaluate((args) => window.loadShape(...args), [id, names[id]]);
        await check(id, files[id]);
    }
    const results = new Map();
    for (const record of await fitted) {
        for (const method of [record.adaptive, record.grid]) {
            method.data = Buffer.from(method.data, "base64");
            assert.equal(method.data.length, method.bytes);
        }
        results.set(record.budget, record);
    }
    fs.writeFileSync(path.join(out, "mesh.f64"), await meshModule()(new File([mesh], "torus.obj")));
    await decodeNatively(meshId, results);
    await check(meshId, results);
    // The count of pieces is only made for the field files.
    assert([...results.values()].every((record) => !record.pieces));
    const { fitMs } = results.values().next().value;
    console.log(
        `${files.length * budgets.length * methods.length} rows match the record. ` +
            `${count.measures} errors recomputed from native values.\n` +
            `${count.payloads} payloads decoded: ${count.values} GPU values within ${worst}.\n` +
            `${count.rays} rays match dense sampling. The mesh took ${Math.round(fitMs)} ms to fit.`,
    );
}

// The fixed sentences on the page must stay true of the recorded measurements.
async function checkWords(study) {
    const { headline, thinParts, errors, values, winners } = await load("describe.js");
    const { objects } = await load("objects.js");
    const html = fs.readFileSync(path.join(site, "index.html"), "utf8").replace(/\s+/g, " ");
    const says = (sentence) => assert(html.includes(sentence), "The page should say: " + sentence);
    const orbits = study[2];
    assert.equal(
        headline(orbits.get(8192)),
        "At 8 KiB the solver is off by 0.21% of the box width near the surface, on average. " +
            "The trilinear 8-bit grid is off by 0.41%.",
    );
    assert.equal(
        thinParts(orbits.get(8192), objects.orbits.thin),
        "At this size the solver keeps all 768 test points inside the rings. " +
            "The trilinear grid keeps 640. " +
            "The refitted cubic grid has the lowest error near the surface, 0.19%.",
    );
    assert.equal(
        thinParts(orbits.get(32768), objects.orbits.thin),
        "At this size both keep all 768 test points inside the rings.",
    );
    assert.match(
        errors(orbits.get(8192)),
        /^The solver .* near the surface\. The grid .* volume\.$/,
    );

    // The large results are the error near the surface, as a share of the box width.
    const large = (record, model) => {
        const text = values(record, model);
        const names = ["adaptive.lead", "grid.lead", "lead.unit", "adaptive.leadNote"];
        return [winners(record).lead, ...names.map((name) => text[name])];
    };
    const at8 = orbits.get(8192);
    const note = "of the box width";
    assert.deepEqual(large(at8, objects.orbits), ["adaptive", "0.21", "0.41", "%", note]);
    const reversed = { ...at8, adaptive: { ...at8.adaptive, near: 0.02 } };
    assert.deepEqual(large(reversed, objects.orbits).slice(0, 2), ["grid", "1.0"]);
    // One lost point must not be rounded up to all, nor one kept point down to none.
    const almost = {
        ...at8,
        adaptive: { ...at8.adaptive, kept: 767 },
        grid: { ...at8.grid, kept: 1 },
        smooth: undefined,
    };
    const words =
        "the solver keeps 767 of 768 test points inside the rings. The trilinear grid keeps 1.";
    assert.equal(thinParts(almost, objects.orbits.thin), "At this size " + words);

    const cases = study.flatMap((results, id) =>
        [...results.values()].map((record) => ({ name: names[id], ...record })),
    );
    const which = (test) => cases.filter(test).map((c) => `${c.name} ${c.budget / 1024}`);
    assert.deepEqual(
        which((c) => c.adaptive.near >= c.grid.near),
        [],
    );
    says(`lower error near the surface than the trilinear grid in all ${cases.length} saved cases`);
    const smooth = which((c) => c.smooth.near < c.adaptive.near);
    assert(smooth.includes("orbits 8") && at8.smooth.kept === at8.total);
    assert(smooth.every((name) => Number(name.split(" ")[1]) <= 32));
    says(
        `lower than that grid in ${cases.length - smooth.length} of the ${cases.length} saved ` +
            `cases. The grid is lower in the other ${smooth.length}, all at 32 KiB or less.`,
    );
    says(
        `Near the surface the solver is lower than the trilinear grid in all ${cases.length} saved ` +
            `cases and lower than the refitted cubic one in ${cases.length - smooth.length}.`,
    );
    checkClaim(says);
    await checkIndex(says);
    assert.equal(winners(at8).smooth, "grid");
    assert.equal(values(at8, objects.orbits)["grid.smooth"], "0.19%");
    const grid = which((c) => c.grid.volume < c.adaptive.volume);
    assert.equal(grid.filter((name) => name.endsWith(" 8")).length, 6);
    says(`lower whole-volume error in ${grid.length}, including every object at 8 KiB`);
    assert.deepEqual(
        which((c) => c.grid.kept > c.adaptive.kept),
        ["gear 8", "gear 12"],
    );
    says("On the gear at 8 and 12 KiB it also keeps more thin-part points.");
    const [a, b, c] = [4, 6, 8].map((kib) => orbits.get(kib * 1024).grid.kept);
    says(`At 4, 6 and 8 KiB it keeps ${a}, ${b} and ${c} of the 768 points in the orbital rings`);

    // Which method's number of separate pieces is closer to the original's.
    const closer = (method) => {
        const found = cases.filter((c) => winners(c).pieces === method);
        return [found.length, [...new Set(found.map((c) => c.name))].sort()];
    };
    assert.deepEqual(closer("adaptive"), [7, ["cube", "orbits", "ring"]]);
    assert.deepEqual(closer("grid"), [8, ["cube", "gear"]]);
    says("closer to the original in 7, the grid's in 8 and the rest are equal");
    says(
        "Those 7 are on the ring, the orbital rings and the cube, and the 8 on the gear and the cube.",
    );
    const sharp = cases.filter((c) => ["gear", "cube"].includes(c.name));
    const loose = sharp.filter((c) => c.pieces.adaptive > c.pieces.original).length;
    says(`around the gear or the cube in ${loose} of their ${sharp.length} cases`);

    // Written by live_fields. The first row is the page's own position.
    const tried = rowsOf("live_positions.csv");
    const cube = tried.filter((row) => row.object === "cube");
    const { budget: size, text: triedText } = objects.cube.tried;
    assert(cube.every((row) => row.KiB * 1024 === size));
    assert.equal(values(study[3].get(size), objects.cube).thinParts, triedText);
    for (const [column, method] of Object.entries({
        solver: "adaptive",
        grid: "grid",
        smooth: "smooth",
        plain: "plain",
    })) {
        const { near, kept } = study[3].get(size)[method];
        assert(Math.abs(cube[0][column + "_near"] - near) < 1e-7, "cube position " + method);
        assert.equal(Number(cube[0][column + "_kept"]), kept);
    }
    const lowest = (measure) =>
        cube.filter((row) =>
            ["grid", "smooth"].every(
                (other) => +row["solver_" + measure] < +row[`${other}_${measure}`],
            ),
        ).length;
    assert.equal(lowest("near"), cube.length);
    const broken = (method) =>
        cube.filter((row) => row[method + "_pieces"] !== row.original_pieces).length;
    assert.equal(
        triedText,
        `In all ${cube.length} positions tried, the solver had the lowest error near the ` +
            `surface. Its cube broke in ${broken("solver")} of them, the trilinear grid's in ` +
            `${broken("grid")} and the cubic grid's in ${broken("smooth")}.`,
    );
    says(
        `In all ${cube.length} positions the solver had a lower error near the surface than the ` +
            `trilinear grid and the refitted cubic one. Over the whole volume it was lower in ${lowest("volume")}.`,
    );
    assert.equal(lowest("volume"), 11);
    assert(+cube[0].grid_volume < +cube[0].solver_volume);
    const lead = Math.round(100 * (1 - cube[0].grid_volume / cube[0].solver_volume));
    says(`In the position shown here the trilinear grid is lower, by ${lead}%.`);
    says(
        `The trilinear grid left more than one piece in ${broken("grid")} of the ${cube.length}, the ` +
            `cubic grid in ${broken("smooth")} and the solver in ${broken("solver")}.`,
    );
    const most = Math.max(...cube.map((row) => +row.grid_pieces));
    assert.equal(+cube[0].grid_pieces, most);
    assert.equal(cube.filter((row) => +row.grid_pieces === most).length, 4);
    says(`one of four where the trilinear grid left ${most}, the most of all`);
    const positions = tried.filter((row) => row.object === "orbits");
    assert(positions.every((row) => row.smooth_kept === row.total));
    assert(positions.every((row) => +row.smooth_near < +row.solver_near));
    says(
        "The refitted cubic grid also kept every point, and there its error near the surface was " +
            `lower than the solver's in all ${positions.length}.`,
    );
    const kept = positions.map((row) => Number(row.grid_kept));
    assert(positions.every((row) => row.solver_kept === row.total));
    const own = positions.findIndex((row) => row.turn_y === "30" && row.turn_x === "0");
    assert.equal(kept[own], c);
    assert.equal(Number(positions[own].grid_pieces), at8.pieces.grid);
    assert(Math.abs(positions[own].solver_near - at8.adaptive.near) < 1e-7);
    // Two positions are equally close to the median. The page uses the one better for the grid.
    const sorted = [...kept].sort((x, y) => x - y);
    const median = (sorted[5] + sorted[6]) / 2;
    assert.equal(c, sorted[6]);
    assert.equal(sorted[6] - median, median - sorted[5]);
    says("one of the two positions nearest the median, the one where the grid keeps more");
    assert.equal(kept.filter((n) => n === 768).length, 1);
    const least = Math.round((100 * Math.min(...kept)) / 768);
    says(`In all ${kept.length} positions the solver kept every point.`);
    says(`The 8-bit grid kept ${least}% to all of them.`);
    says(`In one of the ${kept.length} positions it kept every point`);
}

async function checkPage(page, study) {
    const { values } = await load("describe.js");
    const { objects, budgets } = await load("objects.js");
    const text = (name) => page.locator(`[data-value="${name}"]`).first().textContent();
    const settled = () => page.waitForSelector("html[data-state=ready]", { timeout: 90000 });
    const ready = async () => {
        await settled();
        const number = async (name) => Number((await text(name)).replaceAll(",", ""));
        const budget = 1024 * (await number("budget"));
        assert(
            (await number("adaptive.bytes")) <= budget && (await number("grid.bytes")) <= budget,
        );
        assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    };
    const setBudget = async (budget) => {
        await page.locator("#budget").fill(String(budgets.indexOf(budget)));
        await ready();
    };
    for (const [across, height] of [
        [1440, 900],
        [390, 844],
    ]) {
        await page.setViewportSize({ width: across, height });
        await page.goto(url);
        await ready();
        assert.equal(await text("budget"), "32");
        assert.equal(await text("name"), "Drilled cube");
        assert.equal(await page.getAttribute("html", "data-view"), "compare");
        assert(await page.locator("#divider").isVisible());
        assert(await page.locator("p[data-source=built-in]").count());
        assert(!(await page.locator("#fitting").isVisible()));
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
        assert.equal(await text("budget"), "24");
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
        // Names that the page does not use yet, so that a new design can rely on them.
        await page.evaluate(() => {
            for (const name of [
                "adaptive.lead",
                "grid.lead",
                "lead.unit",
                "adaptive.leadNote",
                "grid.leadNote",
            ]) {
                const el = document.createElement("span");
                el.dataset.value = name;
                document.body.append(el);
            }
        });
        // Every recorded case is reachable, and the page shows its numbers.
        for (const [key, object] of Object.entries(objects)) {
            await page.click(`[data-object=${key}]`);
            await page.waitForFunction(
                (name) => document.querySelector("[data-value=name]").textContent === name,
                object.name,
            );
            for (const budget of budgets) {
                await setBudget(budget);
                const expected = values(study[object.id].get(budget), object);
                const actual = await page.evaluate(
                    (names) =>
                        names.map((n) => document.querySelector(`[data-value="${n}"]`).textContent),
                    Object.keys(expected).filter((name) => name !== "plain.bytes"),
                );
                delete expected["plain.bytes"];
                assert.deepEqual(actual, Object.values(expected), `${key} ${budget}`);
            }
        }
    }
    await checkMissing(page, ready, text);
    await checkImports(page, ready, text, setBudget);
    await page.getByRole("link", { name: "Field explorer" }).click();
    await page.waitForSelector("#scene");
    await page.addInitScript(() => {
        HTMLCanvasElement.prototype.getContext = () => null;
    });
    await page.goto(url);
    await page.waitForSelector("html[data-state=unsupported] #fallback a");
    console.log(
        "Both layouts, 66 recorded cases on the page, controls, missing files, imports, " +
            "cancelling, explorer and fallback passed.",
    );
}

// A field file that does not load leaves the page usable, and is tried again.
async function checkMissing(page, ready, text) {
    const broken = (route) => route.fulfill({ status: 404, body: "" });
    const files = "**/fields/*.bin";
    await page.route(files, broken);
    await page.goto(url);
    await page.waitForSelector("html[data-state=failed]");
    await page.locator("#error").filter({ hasText: "Could not load Drilled cube" }).waitFor();
    await page.unroute(files, broken);
    await page.click("[data-object=orbits]");
    await ready();
    assert(!(await page.locator("#error").isVisible()));
    await page.route(files, broken);
    await page.click("[data-object=gear]");
    await page.locator("#error").filter({ hasText: "Could not load Spur gear" }).waitFor();
    await ready();
    assert.equal(await text("name"), "Orbital rings");
    await page.unroute(files, broken);
}

async function checkImports(page, ready, text, setBudget) {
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
    // The three formats read as the same triangles, so one fit covers them.
    const parse = meshModule();
    const [a, b, c] = await Promise.all(
        [
            [obj, "closed.obj"],
            [ascii, "ascii.stl"],
            [binary, "binary.stl"],
        ].map(([data, name]) => parse(new File([data], name))),
    );
    assert.equal(a.length, 36);
    assert.deepEqual(b, a);
    assert.deepEqual(c, a);

    const requests = [];
    page.on("request", (r) => requests.push(r));
    const give = (name, data) =>
        page.locator("#file").setInputFiles({
            name,
            buffer: Buffer.from(data),
            mimeType: "application/octet-stream",
        });
    // Cancelling the first import returns to the object that was on screen.
    await give("closed.obj", obj);
    await page.waitForSelector("html[data-state=fitting]");
    assert.match(await page.locator("#progressText").textContent(), /^Fitting closed\.obj… \d+%$/);
    await page.click("#cancel");
    await ready();
    assert.equal(await text("name"), "Orbital rings");

    await give("closed.obj", obj);
    await ready();
    assert.equal(await text("name"), "closed.obj");
    assert(await page.locator("aside [data-source=import]").isVisible());
    // Nothing is claimed about thin parts that nobody has marked.
    assert(!(await page.locator("tr[data-thin-only]").isVisible()));
    assert(!(await page.locator("[data-value=thinParts]").isVisible()));
    assert.match(
        await text("headline"),
        /^At 32 KiB the solver is off by [\d.]+% of the box width/,
    );
    assert.match(await text("adaptive.near"), /^0\.\d{5}$/);
    // Every way back leads to the mesh on screen, and its slider still works.
    for (const [name, data, error] of [
        ["bad.stl", "solid", /Broken/],
        ["repeated.obj", obj + "f 1 3 2\n", /duplicate/],
        ["winding.obj", obj.replace("1 3 2", "1 2 3"), /directions/],
        ["open.obj", obj.slice(0, -8), /Open/],
        ["large.obj", Buffer.alloc(4194305), /too large/],
        ["second.obj", obj, null],
    ]) {
        await give(name, data);
        if (error) await page.locator("#error").filter({ hasText: error }).waitFor();
        else await page.click("#cancel");
        await ready();
        assert.equal(await text("name"), "closed.obj");
    }
    for (const budget of [4096, 131072]) await setBudget(budget);
    // Only the solver's own files are fetched. The mesh goes nowhere.
    const program = /\/(worker|solver|mesh)\.js$|\/solver\.wasm$/;
    assert(requests.length > 0);
    for (const request of requests) {
        assert(request.url().startsWith(url) && program.test(request.url()), request.url());
        assert.equal(request.method(), "GET");
    }
    await page.click("[data-object=ring]");
    await ready();
    assert(await page.locator("tr[data-thin-only]").isVisible());
    assert(!(await page.locator("aside [data-source=import]").isVisible()));
}

// A picture made in strips must be the same as one drawn in one go.
async function checkStrips(page) {
    await page.goto(url + "checks");
    const result = await page.evaluate(async () => {
        const { renderer } = await import("./render.js");
        const { loadFields } = await import("./fields.js");
        const { objects } = await import("./objects.js");
        const canvas = document.createElement("canvas");
        canvas.style = "width:180px;height:120px";
        document.body.append(canvas);
        const { gl, upload, still, draw } = await renderer(canvas);
        const field = (await loadFields("orbits")).get(8192);
        const [yaw, tilt, zoom, shift] = objects.orbits.camera;
        await upload(field);
        // The finished picture is still bound for reading.
        const read = () => {
            const pixels = new Uint8Array(4 * canvas.width * canvas.height);
            const area = [0, 0, canvas.width, canvas.height];
            gl.readPixels(...area, gl.RGBA, gl.UNSIGNED_BYTE, pixels);
            return pixels;
        };
        const differences = [];
        for (const view of ["compare", "cost"]) {
            const camera = { yaw, tilt, zoom, shift, divider: 0.5, view };
            const details = [];
            await new Promise((resolve) => {
                new MutationObserver((_, observer) => {
                    details.push(canvas.dataset.detail);
                    if (canvas.dataset.detail !== "sharp") return;
                    observer.disconnect();
                    resolve();
                }).observe(canvas, { attributeFilter: ["data-detail"] });
                draw(camera, false);
            });
            const strips = read();
            still(camera);
            const whole = read();
            const drawn = whole.filter((v, i) => i % 4 === 3 && v).length;
            differences.push([strips.filter((v, i) => v !== whole[i]).length, drawn, details]);
        }
        return { differences, size: [canvas.width, canvas.height] };
    });
    assert.deepEqual(result.size, [270, 180]);
    for (const [different, drawn, details] of result.differences) {
        assert.equal(different, 0, "Strips change the picture");
        assert(drawn > 5000, "Empty picture");
        assert(details.length > 1, "The first picture should be a small one");
    }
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
            return route.fulfill({
                contentType: "text/html",
                body: "<!doctype html>",
            });
        }
        if (!name || name.endsWith("/")) name += "index.html";
        return route.fulfill({ path: path.join(site, name) });
    });
    return page;
}

async function main() {
    const files = await shipped();
    const study = checkRecord(files);
    await checkWords(study);
    const browser = await chromium.launch({
        executablePath: process.env.CHROMIUM,
        args: ["--enable-unsafe-swiftshader", "--use-gl=angle", "--use-angle=swiftshader"],
    });
    try {
        const errors = [];
        const [fields, page] = [await open(browser, errors), await open(browser, errors)];
        await Promise.all([checkFields(fields, files, torus()), checkPage(page, study)]);
        await checkStrips(fields);
        assert.deepEqual(errors, []);
    } finally {
        await browser.close();
    }
}
main().catch((e) => {
    console.error(e);
    process.exitCode = 1;
});
