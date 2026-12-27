// Check when and how large the live page draws, with a simulated clock and graphics card.
import assert from "node:assert/strict";
import { pathToFileURL } from "node:url";
import path from "node:path";

let clock = 0;
Object.defineProperty(globalThis, "performance", { value: { now: () => clock } });
globalThis.requestAnimationFrame = (call) =>
    setImmediate(() => {
        clock = (Math.floor(clock / 16.7) + 1) * 16.7;
        call();
    });
const { pacer } = await import(pathToFileURL(path.resolve(process.argv[2], "pace.js")));
const full = [1300, 870];
const pause = () => new Promise(setImmediate);

// A card that needs `sharp` milliseconds for the full picture and 4 ms for anything at all.
// Rows in the middle cost six times as much as those at the edges.
function device(sharp) {
    let pending = 0;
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
            log.pictures.push({ area, isSharp, at: clock });
        },
        async finished() {
            clock += 4 + pending;
            pending = 0;
            await pause();
        },
    });
    return { pace, log };
}

const until = async (test) => {
    for (let i = 0; i < 5000 && !test(); i++) await pause();
    assert(test(), "The picture did not become sharp");
};

for (const sharp of [5, 50, 200, 800, 3000]) {
    const { pace, log } = device(sharp);
    const last = () => log.pictures.at(-1);
    pace.draw({ yaw: 0 }, false);
    await until(() => last()?.isSharp);
    assert.deepEqual(last().area, full);

    // A drag asks for a new view all the time.
    const before = log.pictures.length;
    for (let i = 1; log.pictures.length < before + 60; i++) {
        pace.draw({ yaw: i }, true);
        await pause();
    }
    const steady = log.pictures.slice(-30);
    const gap = (steady.at(-1).at - steady[0].at) / 29;
    assert(gap <= 34, `${sharp} ms card: ${gap} ms between moving frames`);
    assert(steady.every(({ isSharp }) => !isSharp));
    const [width, height] = last().area;
    if (sharp <= 20) assert.deepEqual([width, height], full);
    else if (sharp >= 200) assert(width < full[0] / 2);

    // Letting go sharpens the same view, in strips.
    log.strips = [];
    const from = clock;
    pace.draw({ yaw: -1 }, false);
    await until(() => last().isSharp);
    const longest = Math.max(...log.strips);
    assert(longest <= Math.max(16, (3 * sharp) / 200), `${sharp} ms card: strip of ${longest} ms`);
    const taken = clock - from;

    // New input in the middle of that is drawn after one strip at most.
    pace.draw({ yaw: -2 }, false);
    const started = log.strips.length;
    for (let i = 0; i < 5000 && log.strips.length < started + 2; i++) await pause();
    if (!last().isSharp) {
        const [asked, count] = [clock, log.pictures.length];
        pace.draw({ yaw: -3 }, true);
        await until(() => log.pictures.length > count);
        assert(last().at - asked <= longest + 4 + 17, "Input waited for a sharp picture");
        assert(!last().isSharp);
    }
    // Asking again for what is already on screen in quick mode must not blur it.
    pace.draw({ yaw: -3 }, false);
    await until(() => last().isSharp);
    const count = log.pictures.length;
    pace.draw({ yaw: -3 }, true);
    for (let i = 0; i < 50; i++) await pause();
    assert.equal(log.pictures.length, count);
    console.log(
        `A card that needs ${sharp} ms: ${width}x${height} while moving, ` +
            `${(1000 / gap).toFixed(0)} frames a second, sharp ${taken.toFixed(0)} ms after.`,
    );
}
