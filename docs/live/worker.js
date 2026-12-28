// Fit one visitor's mesh, then solve every budget. engine.js starts one per mesh.
importScripts("solver.js", "mesh.js");
let wanted, left, api, fitMs;

async function fit(file) {
    api = await LiveSolver();
    const start = performance.now();
    const coords = await triangles(file);
    const ptr = api._malloc(coords.byteLength);
    api.HEAPF64.set(coords, ptr / 8);
    const error = api._fit_mesh(ptr, coords.length / 9);
    api._free(ptr);
    if (error) throw Error(api.UTF8ToString(error));
    fitMs = performance.now() - start;
}

// One budget at a time, the wanted one first. Messages get through in between.
function solveNext() {
    const budget = left.includes(wanted) ? wanted : left[0];
    left = left.filter((other) => other !== budget);
    const start = performance.now();
    const record = JSON.parse(api.UTF8ToString(api._solve(budget)));
    const solveMs = performance.now() - start;
    const payloads = [
        [record.adaptive, api._field_data()],
        [record.grid, api._grid_data()],
    ].map(([method, at]) => (method.data = api.HEAPU8.slice(at, at + method.bytes).buffer));
    postMessage({ type: "result", ...record, fitMs, solveMs }, payloads);
    if (left.length) setTimeout(() => attempt(solveNext));
}

async function attempt(work) {
    try {
        await work();
    } catch (error) {
        postMessage({ type: "error", message: error.message });
    }
}

onmessage = ({ data }) => {
    wanted = data.budget;
    if (!data.file) return;
    left = data.budgets;
    attempt(async () => {
        await fit(data.file);
        solveNext();
    });
};
