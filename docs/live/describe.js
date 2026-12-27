// Turn one result into the text on the page. No DOM and no styling here, so
// tests/live.cjs can check the words against the measurements.
const share = (kept, total) => {
    if (kept === total) return "all";
    if (!kept) return "none";
    return Math.min(99, Math.max(1, Math.round((100 * kept) / total))) + "%";
};

// Counts the known points inside the thin parts that stay inside the stored shape.
// "Here" because the grid's share depends on where the object lies between its samples.
export function headline({ budget, total, adaptive, grid }, thin) {
    const cap = budget / 1024 + " KiB";
    if (!total) return "Your mesh at " + cap + ".";
    const [a, b] = [share(adaptive.kept, total), share(grid.kept, total)];
    if (a === b) return `At ${cap} both keep ${a} of the points inside ${thin}.`;
    return `At ${cap} the solver keeps ${a} of the points inside ${thin}. The 8-bit grid keeps ${b} here.`;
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

// The one measure to show large. The point count says most while the two methods
// differ or lose points. Once both keep every point, or an import has none to
// count, the error near the surface takes over.
export function lead({ total, adaptive, grid }) {
    return Math.min(adaptive.kept, grid.kept) < total ? "kept" : "near";
}

function leadText(method, { total }, measure, thin) {
    if (measure === "near") return [method.near.toFixed(5), "mean error near the surface"];
    const percent = { all: "100", none: "0" }[share(method.kept, total)];
    return [
        percent ?? share(method.kept, total).slice(0, -1),
        `${method.kept} of ${total} points still inside ${thin}`,
    ];
}

const seconds = (ms) => (ms / 1000).toFixed(1) + " s";

// Every value the page can show, by the name used in its data-value attributes.
export function values(result, model) {
    const { total, adaptive, grid, plain, fitMs, solveMs } = result;
    const text = {
        name: model.name,
        headline: headline(result, model.thin),
        errors: errors(result),
        "adaptive.leaves": adaptive.leaves.toLocaleString("en-US"),
        "grid.side": String(grid.side),
    };
    for (const [name, method] of Object.entries({ adaptive, grid, plain })) {
        text[name + ".bytes"] = method.bytes.toLocaleString("en-US");
        text[name + ".kept"] = total ? `${method.kept} / ${total}` : "";
        text[name + ".near"] = method.near.toFixed(5);
        text[name + ".volume"] = method.volume.toFixed(5);
    }
    const measure = lead(result);
    text["lead.unit"] = measure === "kept" ? "%" : "";
    for (const [name, method] of Object.entries({ adaptive, grid })) {
        const [large, note] = leadText(method, result, measure, model.thin);
        text[name + ".lead"] = large;
        text[name + ".leadNote"] = note;
    }
    // The built-in objects also have a count of separate pieces.
    for (const [name, count] of Object.entries(result.pieces ?? {})) {
        text[name + ".pieces"] = String(count);
    }
    // Only an import is fitted on this device.
    if (fitMs) {
        text.fit = seconds(fitMs);
        text.solve = seconds(solveMs);
    }
    return text;
}

// Which method is ahead on each measure: "adaptive", "grid" or "tie". For pieces it
// is the one whose count is closer to the original's.
export function winners(result) {
    const { total, adaptive, grid, pieces } = result;
    const extra = (name) => Math.abs(pieces[name] - pieces.original);
    const pick = (a, b) => (a === b ? "tie" : a < b ? "adaptive" : "grid");
    const ahead = {
        kept: total ? pick(-adaptive.kept, -grid.kept) : "tie",
        pieces: pieces ? pick(extra("adaptive"), extra("grid")) : "tie",
        near: pick(adaptive.near, grid.near),
        volume: pick(adaptive.volume, grid.volume),
    };
    return { ...ahead, lead: ahead[lead(result)] };
}
