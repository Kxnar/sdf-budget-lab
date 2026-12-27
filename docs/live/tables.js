// Makes the lookup tables for a field in a worker, because that takes too long to do while
// a slider moves. The tables for the other budgets are made ahead of time, one by one.
let worker = null;
let busy = null; // The payload that the worker has.
let queue = []; // Payloads still to do, the most urgent first.
let kept = new Map(); // Payload to its tables.
let waiting = new Map(); // Payload to the functions that want its tables.

function next() {
    if (busy || !queue.length) return;
    busy = queue.shift();
    if (!worker) {
        worker = new Worker("tables-worker.js", { type: "module" });
        worker.onmessage = ({ data }) => done(data);
        worker.onerror = () => fallBack();
    }
    worker.postMessage(busy);
}

function done(tables) {
    const payload = busy;
    busy = null;
    const wanted = waiting.get(payload);
    // Tables that nobody needs any more are dropped.
    if (kept.has(payload) || wanted) kept.set(payload, tables);
    waiting.delete(payload);
    for (const { resolve } of wanted ?? []) resolve(tables);
    next();
}

// Without module workers, or for a payload that the worker cannot read, work here. Then an
// error reaches whoever wants the tables.
async function fallBack() {
    const payload = busy;
    const { survey } = await import("./codec.js");
    worker = { postMessage: (bytes) => setTimeout(() => attempt(bytes)) };
    const attempt = (bytes) => {
        try {
            done(survey(new Uint8Array(bytes)));
        } catch (error) {
            const wanted = waiting.get(bytes);
            busy = null;
            waiting.delete(bytes);
            for (const { reject } of wanted ?? []) reject(error);
            next();
        }
    };
    attempt(payload);
}

// Make tables for these payloads, in this order, and forget all others.
export function prepare(payloads) {
    kept = new Map(payloads.map((payload) => [payload, kept.get(payload)]));
    queue = payloads.filter((payload) => !kept.get(payload) && payload !== busy);
    for (const payload of waiting.keys()) {
        if (payload !== busy && !queue.includes(payload)) queue.unshift(payload);
    }
    next();
}

// The tables if they are ready.
export const ready = (payload) => kept.get(payload);

// The tables as soon as they can be made.
export function tablesOf(payload) {
    if (ready(payload)) return Promise.resolve(ready(payload));
    return new Promise((resolve, reject) => {
        waiting.set(payload, [...(waiting.get(payload) ?? []), { resolve, reject }]);
        if (payload !== busy) queue = [payload, ...queue.filter((other) => other !== payload)];
        next();
    });
}
