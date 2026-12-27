// The built-in objects, in the order of the buttons. `id` picks the formula in
// src/apps/live_geometry.hpp. `thin` names the parts that the centre points follow.
// `camera` is yaw, tilt, zoom and vertical shift.
export const objects = {
    ring: { id: 5, name: "Thin ring", thin: "the ring", camera: [0.35, 0.95, 1.75, 0] },
    orbits: { id: 2, name: "Orbital rings", thin: "the rings", camera: [0.56, 0.65, 1.99, 0] },
    spring: { id: 4, name: "Coil spring", thin: "the coil", camera: [0.3, 0.34, 2.13, 0] },
    gear: { id: 1, name: "Spur gear", thin: "the teeth", camera: [0.42, 0.48, 2.03, 0] },
    cube: { id: 3, name: "Drilled cube", thin: "the bars", camera: [-0.59, 0.47, 2.3, 0] },
    knot: { id: 0, name: "Trefoil knot", thin: "the tube", camera: [-0.13, 0.16, 1.94, -0.085] },
};

export function imported(file) {
    const name = file.name.length > 28 ? file.name.slice(0, 24) + "…" : file.name;
    return { id: 6, name, file, camera: [0.42, 0.34, 2.55, 0] };
}

export const opening = { object: "ring", budget: 8 * 1024, view: "compare" };

// The slider covers the measured range, 4 to 128 KiB, with 16 steps per doubling.
export const steps = 80;
export const budgetAt = (step) => (16 + (step % 16)) * 256 * 2 ** Math.floor(step / 16);
export const stepAt = (bytes) => {
    const octave = Math.floor(Math.log2(bytes / 4096));
    return 16 * octave + bytes / (256 * 2 ** octave) - 16;
};
