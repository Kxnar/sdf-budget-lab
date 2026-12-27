const assert = require("node:assert/strict");
const { execFileSync } = require("node:child_process");
const { mkdtempSync, readFileSync, rmSync } = require("node:fs");
const { tmpdir } = require("node:os");
const path = require("node:path");
const { test } = require("node:test");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

const url = pathToFileURL(path.resolve(__dirname, "../docs/demo/index.html")).href;
const ready = (page) => page.locator('#scene[aria-busy="false"]').waitFor({ timeout: 20000 });
const launch = async (t) => {
    const browser = await chromium.launch({
        executablePath: process.env.CHROMIUM,
        args: [
            "--enable-unsafe-swiftshader",
            "--use-gl=angle",
            "--use-angle=swiftshader",
            "--renderer-process-limit=1",
            "--num-raster-threads=1",
        ],
    });
    t.after(() => browser.close());
    return browser;
};

test("touch, keyboard, live counts, light and dark, and fallback", async (t) => {
    const browser = await launch(t);
    const errors = [];
    for (const [width, height] of [
        [1440, 900],
        [390, 844],
    ]) {
        const page = await browser.newPage({
            viewport: { width, height },
            offline: true,
            hasTouch: true,
            reducedMotion: "reduce",
        });
        page.on("pageerror", (e) => errors.push(e.message));
        const assets = [];
        page.on("request", (r) => assets.push(r.url()));
        await page.goto(url);
        await ready(page);
        assert.equal(assets.filter((p) => p.includes("/rays/")).length, 1);
        const canvas = page.locator("#scene");
        for (const colorScheme of ["light", "dark"]) {
            await page.emulateMedia({ colorScheme });
            assert.equal(await page.evaluate(() => document.body.scrollWidth), width);
            const marked = await canvas.screenshot();
            await page.locator("#marks").uncheck();
            assert.ok(!marked.equals(await canvas.screenshot()));
            await page.locator("#marks").check();
        }
        assert.match(await page.innerText("#mesh"), /passed/);
        assert.equal(await page.innerText("#missed"), "9,920");
        await canvas.focus();
        await page.keyboard.press("ArrowRight");
        await ready(page);
        assert.equal(await page.innerText("#camera"), "33° / 25°");
        await page.tap("#typical");
        await page.waitForFunction(() => document.getElementById("memory").value === "6");
        await ready(page);
        assert.equal(await page.innerText("#missed"), "1,410");
        assert.equal(await page.innerText("#memory-value"), "384 KiB");
        await page.tap('label:has(input[value="gauss"])');
        await page.waitForFunction(() => document.querySelector('[value="gauss"]').checked);
        await ready(page);
        assert.match(await page.innerText("#mesh"), /failed/);
        await page.tap('label:has(input[value="ring"])');
        await page.waitForFunction(() => document.querySelector('[value="ring"]').checked);
        await ready(page);
        assert.match(await page.innerText("#ray-summary"), /whole ring/);
        await page.locator("#memory").press("End");
        await ready(page);
        assert.match(await page.innerText("#mesh"), /passed/);
        await page.tap("#show-slices");
        await page.locator("#choices label").nth(2).tap();
        assert.match(await page.innerText("#score"), /247/);
        await page.tap("#show-rays");
        await page.locator("#scene").waitFor();
        await page.tap("#restore");
        await page.waitForFunction(() => document.querySelector('[value="washer"]').checked);
        await ready(page);
        assert.equal(await page.innerText("#missed"), "9,920");
        const { x, y } = await canvas.boundingBox();
        const session = await page.context().newCDPSession(page);
        for (const [type, offset] of [
            ["touchStart", 0],
            ["touchMove", 50],
            ["touchEnd", null],
        ]) {
            const touchPoints = offset === null ? [] : [{ x: x + 55 + offset, y: y + 60 }];
            await session.send("Input.dispatchTouchEvent", { type, touchPoints });
        }
        await ready(page);
        assert.notEqual(await page.innerText("#camera"), "28° / 25°");
        await page.close();
    }
    const page = await browser.newPage({ offline: true });
    await page.addInitScript(() => {
        const original = HTMLCanvasElement.prototype.getContext;
        HTMLCanvasElement.prototype.getContext = function (type, ...args) {
            return type === "webgl2" ? null : original.call(this, type, ...args);
        };
    });
    await page.goto(url);
    assert.ok(await page.isVisible("#slices"));
    assert.match(await page.innerText("#score"), /0 \/ 256/);
    assert.deepEqual(errors, []);
});

test(
    "browser worker against freshly fitted native fields",
    {
        skip: !process.env.SDF_RAY_EXPORT_EXE && "Set SDF_RAY_EXPORT_EXE for native verification",
    },
    async (t) => {
        const browser = await launch(t);
        const page = await browser.newPage({ offline: true });
        await page.goto(url);
        await ready(page);
        for (const name of ["detail", "ring"]) {
            await page.addScriptTag({ url: new URL("rays/" + name + ".js", url).href });
        }
        const cases = await page.evaluate(() => {
            const jobs = [];
            for (const [group, data] of Object.entries(rayData)) {
                for (const key of Object.keys(data.fields)) {
                    jobs.push({ group, key, camera: rayCamera(data.model, 113, -34, 96) });
                }
            }
            for (const [group, key, a, b] of [
                ["washer", "washer-guarded-32", 28, 25],
                ["detail", "washer-guarded-384", 200, 60],
                ["ring", "ring-grid-32", 28, 25],
                ["ring", "ring-grid-96", 28, 25],
            ])
                jobs.push({ group, key, camera: rayCamera(rayData[group].model, a, b, 480) });
            return jobs;
        });
        assert.equal(cases.length, 33);
        const input = cases
            .map(({ key, camera: c }) =>
                [key, c.width, c.height, ...c.corner, ...c.right, ...c.down, ...c.direction].join(
                    " ",
                ),
            )
            .join("\n");
        const dir = mkdtempSync(path.join(tmpdir(), "native-rays-"));
        t.after(() => rmSync(dir, { recursive: true, force: true }));
        execFileSync(process.env.SDF_RAY_EXPORT_EXE, [dir, "--verify"], { input });
        const seen = new Map();
        let different = 0,
            maxDepth = 0,
            paths = 0,
            matches = 0;
        for (const job of cases) {
            const { key, camera } = job;
            const index = seen.get(key) || 0;
            seen.set(key, index + 1);
            const expected = readFileSync(path.join(dir, key + "-" + index));
            const result = await page.evaluate(async ({ group, key, camera }) => {
                const url = URL.createObjectURL(
                    new Blob(["(", rayWorker.toString(), ")()"], { type: "text/javascript" }),
                );
                const worker = new Worker(url);
                const { model, fields } = rayData[group];
                const values = await new Promise((resolve, reject) => {
                    worker.onmessage = (e) => resolve(e.data);
                    worker.onerror = reject;
                    worker.postMessage({ key, model, field: fields[key], camera, verify: true });
                });
                worker.terminate();
                URL.revokeObjectURL(url);
                const bytes = new Uint8Array(values.depths.buffer);
                let raw = "";
                for (let i = 0; i < bytes.length; i += 8192)
                    raw += String.fromCharCode(...bytes.subarray(i, i + 8192));
                return { data: btoa(raw), missed: values.missed, extra: values.extra };
            }, job);
            const actual = Buffer.from(result.data, "base64");
            assert.equal(actual.length, expected.length);
            assert.equal(actual.length, 16 * camera.width * camera.height);
            let missed = 0,
                extra = 0;
            for (let offset = 0; offset < actual.length; offset += 8) {
                const a = actual.readDoubleLE(offset),
                    b = expected.readDoubleLE(offset);
                ++paths;
                if (a < 0 !== b < 0) ++different;
                if (a >= 0 && b >= 0) {
                    maxDepth = Math.max(maxDepth, Math.abs(a - b));
                    ++matches;
                }
                if (offset % 16 === 0) {
                    const hit = actual.readDoubleLE(offset + 8) >= 0;
                    if (a >= 0 && !hit) ++missed;
                    if (a < 0 && hit) ++extra;
                }
            }
            assert.equal(result.missed, missed);
            assert.equal(result.extra, extra);
            if (key === "washer-guarded-32" && camera.width === 480) {
                assert.equal(await page.innerText("#missed"), missed.toLocaleString("en-US"));
                assert.equal(await page.innerText("#extra"), extra.toLocaleString("en-US"));
            }
        }
        t.diagnostic(JSON.stringify({ rays: paths / 2, paths, different, matches, maxDepth }));
        assert.equal(different, 0);
        assert.ok(maxDepth < 1e-8);
    },
);
