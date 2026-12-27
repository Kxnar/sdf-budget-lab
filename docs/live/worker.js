importScripts("solver.js", "mesh.js");
const solver = LiveSolver();
let fitted = -1;
let idle;

async function fit(api, id, file) {
    const coords = file ? await triangles(file) : null;
    const ptr = coords ? api._malloc(coords.byteLength) : 0;
    try {
        if (ptr) api.HEAPF64.set(coords, ptr / 8);
        const error = api._fit_scene(id, ptr, coords ? coords.length / 9 : 0);
        if (error) throw Error(api.UTF8ToString(error));
        fitted = id;
    } finally {
        if (ptr) api._free(ptr);
    }
}

async function solve({ id, file, budget }) {
    const api = await solver;
    let start = performance.now();
    const loaded = id !== fitted || !!file;
    if (loaded) await fit(api, id, file);
    const fitMs = loaded ? performance.now() - start : 0;
    start = performance.now();
    api._allocate_field(budget);
    const allocateMs = performance.now() - start;
    api._build_grid(budget);
    api._measure();
    const total = api._centre_count();
    const method = (at, bytes, grid) => ({
        data: api.HEAPU8.slice(at, at + bytes).buffer,
        bytes,
        // An import has no known thin parts, so there is no count to give.
        kept: total ? api._centres_inside(grid) : null,
        near: api._near_error(grid),
        volume: api._volume_error(grid),
    });
    const adaptive = method(api._field_data(), api._field_size(), 0);
    const grid = method(api._grid_data(), api._grid_size(), 1);
    grid.side = api._grid_side();
    // A split replaces a 20-byte leaf by a 4-byte branch and eight leaves.
    adaptive.leaves = 1 + 7 * ((adaptive.bytes - 20) / 144);
    if (Math.max(adaptive.bytes, grid.bytes) > budget) throw Error("Invalid field size.");
    postMessage({ type: "result", id, budget, total, adaptive, grid, fitMs, allocateMs }, [
        adaptive.data,
        grid.data,
    ]);
    prepare(api);
}

// Fill in the other grid sizes while nothing else is waiting, so that dragging
// does not have to. Each step builds one grid and then lets messages through.
function prepare(api) {
    clearTimeout(idle);
    idle = setTimeout(() => {
        if (api._prepare_grid()) prepare(api);
    }, 30);
}

// The page sends at most one request at a time and keeps just the newest pending input.
onmessage = ({ data }) => {
    clearTimeout(idle);
    solve(data).catch((e) => postMessage({ type: "error", message: e.message }));
};
