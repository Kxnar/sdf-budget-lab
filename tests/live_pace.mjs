// Check when and how large the live page draws, with a simulated clock and graphics card.
import assert from "node:assert/strict";
import path from "node:path";
import { pathToFileURL } from "node:url";

// Time only moves when nothing else is left to do.
let clock = 0;
let timers = [];
const real = globalThis.setTimeout;
Object.defineProperty(globalThis, "performance", { value: { now: () => clock } });
const later = (call, ms = 0) => void timers.push({ call, at: clock + Math.max(1, ms) });
globalThis.setTimeout = later;
globalThis.requestAnimationFrame = (call) => later(call, 16.7 - (clock % 16.7));
async function until(test, limit) {
    const end = clock + limit;
    while (!test()) {
        await new Promise(setImmediate);
        if (test()) return;
        timers.sort((a, b) => a.at - b.at);
        const next = timers.shift();
        assert(next && next.at <= end, "Nothing happened in time");
        clock = Math.max(clock, next.at);
        next.call();
    }
}

const file = path.resolve(process.argv[2], "pace.js");
const { pacer } = await import(pathToFileURL(file));
const full = [1300, 870];

// A card that needs `sharp` milliseconds for the full picture. Rows in the middle cost six
// times as much as those at the edges. A lazy card runs at a fifth of its speed unless it
// was busy for most of the last 300 ms.
function device(sharp, lazy) {
    let pending = 0;
    let freeAt = 0;
    let work = []; // [start, end] of what it did lately.
    const log = { pictures: [], strips: [], rows: [] };
    const weight = (y) => (Math.abs(y - 0.5) < 0.25 ? 12 / 7 : 2 / 7);
    const pace = pacer({
        size: () => full,
        paint(view, [w, h], from, to, quick) {
            let rows = 0;
            for (let row = from; row < to; row++) rows += weight((row + 0.5) / h);
            pending += (sharp * rows * w) / (full[0] * full[1]);
            if (from === 0) log.rows = [];
            log.rows.push([from, to]);
            if (!quick) log.strips.push(pending);
        },
        present(area, isSharp) {
            // Every row was drawn once and in order.
            let next = 0;
            for (const [from, to] of log.rows) {
                assert.equal(from, next);
                next = to;
            }
            assert.equal(next, area[1]);
            log.pictures.push({ area, isSharp, at: freeAt, asked: clock });
            pending += 1;
        },
        finished() {
            const start = Math.max(clock, freeAt);
            work = work.filter(([, end]) => end > start - 300);
            const busy = work.reduce((sum, [a, b]) => sum + b - Math.max(a, start - 300), 0);
            freeAt = start + 0.5 + pending * (lazy && busy < 0.8 * 300 ? 5 : 1);
            work.push([start, freeAt]);
            pending = 0;
            // The page looks every few milliseconds.
            return new Promise((resolve) => later(resolve, freeAt - clock + (clock % 4)));
        },
    });
    return { pace, log };
}

for (const [sharp, lazy] of [
    [5, false],
    [50, false],
    [50, true],
    [200, false],
    [800, false],
    [3000, false],
]) {
    const name = `A ${lazy ? "lazy " : ""}card that needs ${sharp} ms`;
    const { pace, log } = device(sharp, lazy);
    const last = () => log.pictures.at(-1);
    pace.draw({ yaw: 0 }, false);
    await until(() => last()?.isSharp, 30000);
    assert.deepEqual(last().area, full);

    // A drag asks for a new view on every screen refresh.
    let dragging = true;
    let turn = 0;
    const drag = () => {
        if (!dragging) return;
        pace.draw({ yaw: ++turn }, true);
        requestAnimationFrame(drag);
    };
    const begun = clock;
    drag();
    await until(() => clock > begun + 4000, 4100);
    dragging = false;
    const steady = log.pictures.filter(({ asked }) => asked > begun + 2000);
    const gap = (steady.at(-1).asked - steady[0].asked) / (steady.length - 1);
    assert(gap <= 34, `${name}: ${gap} ms between moving frames`);
    assert(steady.every(({ isSharp }) => !isSharp));
    const middle = steady.map(({ area }) => area).sort((a, b) => a[0] - b[0]);
    const [width, height] = middle[middle.length >> 1];
    if (sharp <= 20) assert.deepEqual([width, height], full);
    // Not much smaller than what fits in the time.
    const fits = Math.min(1, Math.sqrt(20 / sharp));
    assert(width > 0.75 * fits * full[0], `${name}: only ${width} pixels wide`);

    // Letting go sharpens the same view, in strips.
    log.strips = [];
    const from = clock;
    pace.draw({ yaw: -1 }, false);
    await until(() => last().isSharp, 30000);
    const longest = Math.max(...log.strips);
    assert(longest <= Math.max(16, (3 * sharp) / 200), `${name}: a strip of ${longest} ms`);
    const taken = clock - from;

    // New input in the middle of that is drawn once the strips under way are done.
    pace.draw({ yaw: -2 }, false);
    const started = log.strips.length;
    await until(() => log.strips.length >= started + 3 || last().isSharp, 30000);
    if (!last().isSharp) {
        const [asked, count] = [clock, log.pictures.length];
        pace.draw({ yaw: -3 }, true);
        await until(() => log.pictures.length > count, 30000);
        assert(last().asked - asked <= longest + 8, `${name}: input waited`);
        assert(!last().isSharp);
    }
    // Asking again for what is already on screen in quick mode must not blur it.
    pace.draw({ yaw: -3 }, false);
    await until(() => last().isSharp, 30000);
    const count = log.pictures.length;
    pace.draw({ yaw: -3 }, true);
    let waited = false;
    later(() => (waited = true), 500);
    await until(() => waited, 1000);
    assert.equal(log.pictures.length, count);
    console.log(
        `${name}: ${width}x${height} while moving, ${(1000 / gap).toFixed(0)} frames a second, ` +
            `sharp ${taken.toFixed(0)} ms after.`,
    );
}
globalThis.setTimeout = real;
