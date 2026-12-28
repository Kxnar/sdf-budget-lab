// Decides how large to draw and when. It measures how long the graphics card takes, so the
// same page works on a slow phone and a fast desktop.
//
// While something moves, frames get as many pixels as fit in the time for about 30 a
// second. Afterwards the picture is drawn again at twice the width until it is sharp. Those
// larger pictures are made in short strips out of sight, and a new request stops them, so
// input waits for a few strips at most.
//
// Work is handed over a little early, before the last piece is finished. Many cards lower
// their clock when they are idle between frames. They would then look slow, get less to do
// and stay slow.
const frameTime = 28; // Milliseconds for one moving frame.
const stripTime = 10;
const mostStrips = 200;
const queued = 3; // Strips handed over at a time.
const leastShare = 0.004; // Of the sharp picture's pixels.

const wait = (ms) => new Promise((resolve) => setTimeout(resolve, ms));

// `size` gives the sharp picture's [width, height]. `paint(view, size, from, to, quick)`
// draws rows and `present(size, sharp)` shows a finished picture. `finished()` resolves once the
// graphics card has done everything so far.
export function pacer({ size, paint, present, finished }) {
    let asked = null; // The latest request.
    let running = false;
    let drawn = ""; // What the picture on screen shows.
    let share = 0.08; // Of the sharp picture's pixels, for moving frames.
    let cost = 0; // Milliseconds per pixel of the last picture.
    let usual = 0; // Milliseconds of the last moving frame.
    let last = Promise.resolve(); // The moving frame handed over last.
    let idleSince = 0; // When the card finished its last moving frame.

    const scaled = (scale) => size().map((length) => Math.max(8, Math.round(length * scale)));

    function quickFrame(view) {
        const area = scaled(Math.sqrt(share));
        const tried = share;
        const start = performance.now();
        paint(view, area, 0, area[1], true);
        present(area, false);
        last = finished().then(() => {
            const now = performance.now();
            usual = now - Math.max(start, idleSince);
            idleSince = now;
            cost = usual / (area[0] * area[1]);
            // Leave the size alone when it is about right, so that the picture stays calm.
            // A frame that was handed over before the last change has nothing new to say.
            if (tried === share && (usual > 1.15 * frameTime || usual < 0.75 * frameTime)) {
                const change = Math.min(1.6, Math.max(0.3, frameTime / usual));
                share = Math.min(1, Math.max(leastShare, share * change));
            }
        });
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
            const start = performance.now();
            const waiting = [];
            for (let i = 0; i < strips; i++) {
                const [from, to] = [i, i + 1].map((k) => Math.round((k * area[1]) / strips));
                paint(request.view, area, from, to, false);
                waiting.push(finished());
                if (waiting.length === queued) await waiting.shift();
                if (asked !== request) return;
            }
            await waiting.pop();
            if (asked !== request) return;
            cost = (performance.now() - start) / pixels;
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
                if (!known) {
                    const before = last;
                    quickFrame(request.view);
                    // Hand over the next one when this one is about half done.
                    await before;
                    await Promise.race([last, wait(0.5 * usual)]);
                }
                if (asked === request) await last;
                if (asked === request && !request.quick) await sharpen(request);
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
