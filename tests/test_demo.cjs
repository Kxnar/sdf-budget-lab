// Optional offline browser checks. See docs/demo/README.md.
const assert = require("node:assert/strict");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { test } = require("node:test");
const { chromium } = require("playwright");

test("field explorer", async (t) => {
    const browser = await chromium.launch({ executablePath: process.env.CHROMIUM });
    t.after(() => browser.close());
    const page = await browser.newPage({ offline: true, hasTouch: true });
    const errors = [];
    page.on("pageerror", (error) => errors.push(error.message));
    page.on("request", (request) => {
        if (!/^(file:|blob:null\/)/.test(request.url())) errors.push(request.url());
    });
    await page.goto(pathToFileURL(path.resolve(__dirname, "../docs/demo/index.html")).href);
    if (await page.locator("#show-slices").isVisible()) await page.locator("#show-slices").click();
    const choose = (name, value) =>
        page.locator(`label:has(input[name="${name}"][value="${value}"])`).click();
    const pixel = (id, x, y) =>
        page
            .locator(id)
            .evaluate(
                (canvas, [x, y]) =>
                    [...canvas.getContext("2d").getImageData(x, y, 1, 1).data].slice(0, 3),
                [x, y],
            );

    for (const width of [1366, 390, 320]) {
        await page.setViewportSize({ width, height: 820 });
        await page.locator("#reset").click();
        assert.match(await page.textContent("#score"), /^0 \/ 256/);
        assert.equal(await page.textContent("#bytes"), "32,064");
        const [r, g] = await pixel("#truth", 693, 400);
        assert.ok(g > r); // Real tube interior
        const [red, green] = await pixel("#estimate", 693, 400);
        assert.ok(red > green); // Missing interior
        await page.locator(".pair").focus();
        await page.keyboard.press("ArrowLeft");
        assert.match(await page.textContent("#sample"), /0\.545, 0\.000/);
        await page.keyboard.press("Escape");
        assert.equal(await page.isVisible("#sample"), false);
        await page.locator("#estimate").tap();
        assert.equal(await page.isVisible("#sample"), true);
        await choose("method", 2);
        assert.match(await page.textContent("#score"), /^247 \/ 256/);
        const before = await page.locator("#estimate").screenshot();
        await page.locator("#cells").check();
        assert.ok(!before.equals(await page.locator("#estimate").screenshot()));
        await page.locator("#cells").uncheck();
        await choose("method", 5);
        assert.match(await page.textContent("#score"), /^256 \/ 256/);
        await choose("budget", 65536);
        assert.equal(await page.textContent("#cap"), "64 KiB");
        await choose("budget", 32768);
        await choose("shape", "double_sphere");
        await choose("method", 0);
        assert.match(await page.textContent("#score"), /^0 \/ 128/);
        assert.deepEqual(await pixel("#estimate", 400, 400), [255, 207, 98]);
        await choose("view", "error");
        assert.equal(await page.isVisible("#error-key"), true);
        assert.notDeepEqual(await pixel("#estimate", 400, 400), [255, 207, 98]);
        await page.locator("#reset").click();
        assert.equal(await page.isVisible("#sign-key"), true);
        assert.equal(await page.evaluate(() => document.body.scrollWidth), width);
    }
    // Read back actual checked controls and rendered metrics for every field.
    await page.setViewportSize({ width: 1366, height: 820 });
    for (const shape of ["torus", "double_sphere"]) {
        await choose("shape", shape);
        for (const budget of [8192, 16384, 32768, 65536]) {
            await choose("budget", budget);
            for (let i = 0; i < 6; i++) {
                await choose("method", i);
                const result = await page.evaluate(() => ({
                    method: document.querySelector('[name="method"]:checked').value,
                    metrics: [...document.querySelectorAll("dd")].map((el) => el.textContent),
                }));
                const expected = await page.evaluate(
                    ([shape, budget, i]) => {
                        const candidates = fields.filter(
                            (f) => f.shape === shape && f.budget === budget,
                        );
                        const { volume, near, tail, bytes } = candidates[i];
                        return [
                            volume.toFixed(5),
                            near.toFixed(5),
                            tail.toFixed(5),
                            bytes.toLocaleString("en-GB"),
                        ];
                    },
                    [shape, budget, i],
                );
                assert.equal(result.method, String(i));
                assert.deepEqual(result.metrics, expected);
            }
        }
    }
    assert.deepEqual(errors, []);
});
