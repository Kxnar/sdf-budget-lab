// Decides how large to draw and when. It measures how long the graphics card takes, so the
// same page works on a slow phone and a fast desktop.
//
// While something moves, frames get as many pixels as fit in the time for about 30 a
// second. Afterwards the picture is drawn again at twice the width until it is sharp. Those
// larger pictures are made in short strips out of sight, and a new request stops them, so
// input never waits for more than one strip.
const frameTime = 24; // Milliseconds for one moving frame, which leaves time for the page.
const stripTime = 12;
const mostStrips = 200;
const leastShare = 0.004; // Of the sharp picture's pixels.

// `size` gives the sharp picture's [width, height]. `paint(view, size, from, to, quick)`
// draws rows and `present(size, sharp)` shows a finished picture. `finished()` resolves once the
// graphics card has done everything so far.
export function pacer({ size, paint, present, finished }) {
    let asked = null; // The latest request.
    let running = false;
    let drawn = ""; // What the picture on screen shows.
    let share = 0.08; // Of the sharp picture's pixels, for moving frames.
    let cost = 0; // Milliseconds per pixel of the last picture, without the overhead.
    let overhead = Infinity; // The shortest time seen for any drawing at all.

    const scaled = (scale) => size().map((length) => Math.max(8, Math.round(length * scale)));
    const timed = async (draw) => {
        const start = performance.now();
        draw();
        await finished();
        const ms = performance.now() - start;
        overhead = Math.min(overhead, ms);
        return ms;
    };

    async function quickFrame(view) {
        const area = scaled(Math.sqrt(share));
        const ms = await timed(() => {
            paint(view, area, 0, area[1], true);
            present(area, false);
        });
        cost = (ms - 0.5 * overhead) / (area[0] * area[1]);
        // Leave the size alone when it is about right, so that the picture stays calm.
        if (ms > 1.15 * frameTime || ms < 0.7 * frameTime) {
            const change = Math.min(1.6, Math.max(0.3, frameTime / ms));
            share = Math.min(1, Math.max(leastShare, share * change));
        }
    }

    async function sharpen(request) {
        let scale = Math.sqrt(share);
        do {
            scale = Math.min(1, 2 * scale);
            const area = scaled(scale);
            const pixels = area[0] * area[1];
            // Strips through the object cost up to about three times the average.
            const wanted = Math.ceil((3 * cost * pixels) / stripTime);
            const strips = Math.min(mostStrips, area[1], Math.max(1, wanted));
            let total = 0;
            for (let i = 0; i < strips; i++) {
                const [from, to] = [i, i + 1].map((k) => Math.round((k * area[1]) / strips));
                const ms = await timed(() => paint(request.view, area, from, to, false));
                if (asked !== request) return;
                total += Math.max(0, ms - overhead);
            }
            cost = total / pixels;
            present(area, scale === 1);
        } while (scale < 1);
    }

    async function run() {
        running = true;
        try {
            for (let request = null; asked !== request; ) {
                request = asked;
                const key = JSON.stringify([request.view, size()]);
                const known = key === drawn;
                drawn = key;
                if (!known) await quickFrame(request.view);
                if (asked === request && !request.quick) await sharpen(request);
                // Take the newest input just before the next frame.
                if (asked !== request) await new Promise(requestAnimationFrame);
            }
        } finally {
            running = false;
        }
    }

    return {
        // `quick` means that more requests are likely to follow.
        draw(view, quick) {
            asked = { view: { ...view }, quick };
            if (!running) run();
        },
        // Call this when the fields have changed.
        forget() {
            drawn = "";
        },
    };
}
