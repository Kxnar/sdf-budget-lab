// Turn one result into the text on the page. No DOM and no styling here, so
// tests/live.cjs can check the words against the measurements.
const share = (kept, total) => {
    if (kept === total) return "all";
    if (!kept) return "none";
    return Math.min(99, Math.max(1, Math.round((100 * kept) / total))) + "%";
};

export function headline({ budget, total, adaptive, grid }, thin) {
    const cap = budget / 1024 + " KiB";
    if (!total) return "Your mesh at " + cap + ".";
    const [a, b] = [share(adaptive.kept, total), share(grid.kept, total)];
    if (a === b) return `At ${cap} both keep ${a} of ${thin}.`;
    return `At ${cap} the solver keeps ${a} of ${thin} and the plain grid keeps ${b}.`;
}

export function errors({ adaptive, grid }) {
    const near = adaptive.near < grid.near;
    const volume = adaptive.volume < grid.volume;
    const winner = (solver) => (solver ? "The solver" : "The grid");
    if (near === volume)
        return winner(near) + " has the lower error, near the surface and over the whole volume.";
    return (
        winner(near) +
        " has the lower error near the surface. " +
        winner(volume) +
        " has the lower error over the whole volume."
    );
}

function time(ms) {
    if (ms < 0.1) return "under 0.1 ms";
    return ms < 1000 ? ms.toFixed(1) + " ms" : (ms / 1000).toFixed(1) + " s";
}

// Every value the page can show, by the name used in its data-value attributes.
export function values(result, model, fitMs) {
    const { total, adaptive, grid } = result;
    const method = (m) => ({
        bytes: m.bytes.toLocaleString("en-US"),
        kept: total ? `${m.kept} / ${total}` : "",
        near: m.near.toFixed(5),
        volume: m.volume.toFixed(5),
    });
    const flat = (name, group) =>
        Object.entries(group).map(([key, value]) => [name + "." + key, value]);
    return Object.fromEntries([
        ...flat("adaptive", method(adaptive)),
        ...flat("grid", method(grid)),
        ["adaptive.cells", adaptive.cells.toLocaleString("en-US")],
        ["grid.side", String(grid.side)],
        ["name", model.name],
        ["headline", headline(result, model.thin)],
        ["errors", errors(result)],
        ["fit", time(fitMs)],
        ["allocate", time(result.allocateMs)],
    ]);
}

// Which method is ahead on each measure: "adaptive", "grid" or "tie".
export function winners({ total, adaptive, grid }) {
    const pick = (a, b) => (a === b ? "tie" : a < b ? "adaptive" : "grid");
    return {
        kept: total ? pick(-adaptive.kept, -grid.kept) : "tie",
        near: pick(adaptive.near, grid.near),
        volume: pick(adaptive.volume, grid.volume),
    };
}
