// The built-in objects, in the order of the buttons. The key names the field file.
// `id` is the shape's number in src/apps/live_geometry.hpp. `thin` names the parts
// that the counted points lie in. `camera` is yaw, tilt, zoom and vertical shift.
const builtIn = [
    { key: "ring", id: 5, name: "Thin ring", thin: "the ring", camera: [0.35, 0.95, 1.75, 0] },
    {
        key: "orbits",
        id: 2,
        name: "Orbital rings",
        thin: "the rings",
        camera: [1.084, 0.65, 1.99, 0],
    },
    { key: "spring", id: 4, name: "Coil spring", thin: "the coil", camera: [0.3, 0.34, 2.13, 0] },
    { key: "gear", id: 1, name: "Spur gear", thin: "the teeth", camera: [0.42, 0.48, 2.03, 0] },
    {
        key: "cube",
        id: 3,
        name: "Drilled cube",
        thin: "the bars",
        camera: [-0.59, 0.47, 2.0, 0],
        // Shown at this size instead of the points kept. From tests/live_positions.csv.
        tried: {
            budget: 32 * 1024,
            text:
                "In all 12 positions tried, the solver had the lowest error near the surface. " +
                "Its cube broke in 2 of them, the trilinear grid's in 5 and the cubic grid's in 1.",
        },
    },
    {
        key: "knot",
        id: 0,
        name: "Trefoil knot",
        thin: "the tube",
        camera: [-0.13, 0.16, 1.94, -0.085],
    },
];
export const objects = Object.fromEntries(builtIn.map((object) => [object.key, object]));

export function imported(file) {
    const name = file.name.length > 28 ? file.name.slice(0, 24) + "…" : file.name;
    return { name, file, camera: [0.42, 0.34, 2.55, 0] };
}

// The slider's stops, as in src/apps/live_fields.cpp.
export const budgets = [4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128].map((kib) => kib * 1024);

export const opening = { object: "cube", budget: 32 * 1024, view: "compare" };
