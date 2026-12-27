importScripts("solver.js", "mesh.js");
const solver = LiveSolver();
let fitted = -1;

async function solve({ id, file, budget }) {
    const api = await solver;
    if (id !== fitted || file) {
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
    const start = performance.now();
    api._allocate_field(budget);
    const ms = performance.now() - start;
    api._build_grid(budget);
    const n = api._resolution();
    const copy = (at, size) => api.HEAPU8.slice(at, at + size).buffer;
    const field = copy(api._field_data(), api._field_size());
    const grid = copy(api._grid_data(), 4 * n ** 3);
    if (field.byteLength > budget || grid.byteLength > budget) throw Error("Invalid field size.");
    const leaves = 1 + 7 * ((field.byteLength - 20) / 144);
    const errors = [api._mean_error(0), api._mean_error(1)];
    postMessage({ field, grid, n, id, budget, ms, errors, leaves }, [field, grid]);
}

// The page sends at most one request at a time and keeps just the newest pending input.
onmessage = ({ data }) => solve(data).catch((e) => postMessage({ error: e.message }));
