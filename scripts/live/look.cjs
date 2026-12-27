// Draw the original, the bricks, the plain grid and the fitted grid from one
// camera with the page's own renderer. Input comes from src/apps/live_look.cpp.
// Arguments: data folder, output folder, KiB (8,32), object numbers...
const fs = require("node:fs");
const path = require("node:path");
const { chromium } = require("playwright-core");
const [, , data, out, budgets, ...ids] = process.argv;
const live = path.join(__dirname, "../../docs/live");
const url = "https://example.test/";
const size = 460;

async function main() {
    const browser = await chromium.launch({
        executablePath: process.env.CHROMIUM,
        args: ["--enable-unsafe-swiftshader", "--use-gl=angle", "--use-angle=swiftshader"],
    });
    const context = await browser.newContext({ deviceScaleFactor: 2 });
    const page = await context.newPage();
    page.on("pageerror", (e) => console.log(e.message));
    await page.route("**/*", (route) => {
        const name = new URL(route.request().url()).pathname.slice(1);
        if (name.startsWith("data/")) {
            return route.fulfill({ path: path.join(data, name.slice(5)) });
        }
        if (!name) {
            const style = `body{margin:0;background:#f0f1ed}canvas{width:${size}px;height:${size}px}`;
            const body = `<!doctype html><style>${style}</style><canvas id=a></canvas><canvas id=b>`;
            return route.fulfill({ contentType: "text/html", body });
        }
        if (name.startsWith("fine/") && name.endsWith("grid.glsl")) {
            // The same walk over float samples of the source, for the original.
            const text = fs.readFileSync(path.join(live, "grid.glsl"), "utf8");
            return route.fulfill({
                body: text.replace("usampler3D grid", "sampler3D grid"),
            });
        }
        return route.fulfill({
            path: path.join(live, name.replace("fine/", "")),
        });
    });
    await page.goto(url);
    await page.evaluate(async () => {
        const plain = await import("/render.js");
        const get = async (name) => (await fetch("/data/" + name)).arrayBuffer();
        window.main = await plain.renderer(document.getElementById("a"));
        const fetched = window.fetch;
        window.fetch = (name) => fetched(name.endsWith(".glsl") ? "/fine/" + name : name);
        window.fine = await plain.renderer(document.getElementById("b"));
        window.fetch = fetched;
        const { objects } = await import("/objects.js");
        const cameras = Object.fromEntries(Object.values(objects).map((o) => [o.id, o.camera]));
        cameras[7] = cameras[5];
        const view = (id, divider) => {
            const [yaw, tilt, zoom, shift] = cameras[id];
            return { yaw, tilt, zoom, shift, divider, view: "compare" };
        };
        const flush = ({ gl }) =>
            gl.readPixels(0, 0, 1, 1, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array(4));
        window.drawFine = async (id) => {
            const { gl, loc, draw } = window.fine;
            const samples = new Float32Array(await get(id + ".fine"));
            const n = Math.round(Math.cbrt(samples.length));
            const lowest = samples.slice();
            for (const stride of [1, n, n * n]) {
                for (let i = 0; i + stride < lowest.length; i++) {
                    if (lowest[i + stride] < lowest[i]) lowest[i] = lowest[i + stride];
                }
            }
            const pairs = new Float32Array(2 * samples.length);
            samples.forEach((v, i) => {
                pairs[2 * i] = v;
                pairs[2 * i + 1] = lowest[i];
            });
            gl.activeTexture(gl.TEXTURE0);
            gl.texImage3D(gl.TEXTURE_3D, 0, gl.RG32F, n, n, n, 0, gl.RG, gl.FLOAT, pairs);
            gl.uniform2f(loc("gridRange"), 0, 1);
            gl.uniform1i(loc("resolution"), n);
            draw(view(id, -1), false);
            flush(window.fine);
        };
        window.drawField = async (id, kib, method, side) => {
            const brick = await get(`${id}-${kib}.brick`);
            const grid = await get(`${id}-${kib}.${method === "fitted" ? "fitted" : "grid"}`);
            window.main.upload({
                adaptive: { data: brick },
                grid: { data: grid, side },
            });
            window.main.draw(view(id, method === "brick" ? 2 : -1), false);
            flush(window.main);
        };
    });
    fs.mkdirSync(out, { recursive: true });
    const save = async (canvas, name) => {
        const image = await page.locator(canvas).screenshot();
        fs.writeFileSync(path.join(out, name), image);
    };
    for (const id of ids) {
        const info = JSON.parse(fs.readFileSync(path.join(data, id + ".json")));
        await page.evaluate((id) => window.drawFine(id), id);
        await save("#b", `${id}-original.png`);
        for (const kib of budgets.split(",")) {
            for (const method of ["brick", "grid", "fitted"]) {
                const args = [id, kib, method, info[kib].side];
                await page.evaluate((args) => window.drawField(...args), args);
                await save("#a", `${id}-${kib}-${method}.png`);
            }
        }
        console.log(id);
    }
    await browser.close();
}
main().catch((e) => {
    console.error(e);
    process.exit(1);
});
