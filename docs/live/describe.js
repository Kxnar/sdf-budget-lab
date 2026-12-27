// Turn one result into the text on the page. No DOM and no styling here, so
// tests/live.cjs can check the words against the measurements.
const share = (kept, total) => {
    if (kept === total) return "all";
    if (!kept) return "none";
    return Math.min(99, Math.max(1, Math.round((100 * kept) / total))) + "%";
};

// The error near the surface as a percentage of the width of the box around the shape,
// which is two units.
export const percent = (error) => (50 * error).toPrecision(2);

export function headline({ budget, adaptive, grid }) {
    return (
        `At ${budget / 1024} KiB the solver is off by ${percent(adaptive.near)}% of the box width ` +
        `near the surface, on average. The 8-bit grid is off by ${percent(grid.near)}%.`
    );
}

// About the thin parts of one shape at one size. The grid's share depends on where the
// shape lies between its samples and on how the grid is read, so claim nothing wider.
export function thinParts({ total, adaptive, grid }, thin) {
    if (!total) return "";
    const [a, b] = [share(adaptive.kept, total), share(grid.kept, total)];
    const points = `of the ${total} known points inside ${thin}`;
    if (a === b) return `At this size both keep ${a} ${points}.`;
    return `At this size the solver keeps ${a} ${points} and the grid ${b}.`;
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

const seconds = (ms) => (ms / 1000).toFixed(1) + " s";

// Every value the page can show, by the name used in its data-value attributes.
export function values(result, model) {
    const { total, adaptive, grid, plain, fitMs, solveMs } = result;
    const text = {
        name: model.name,
        headline: headline(result),
        thinParts: thinParts(result, model.thin),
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
    // The large results.
    text["lead.unit"] = "%";
    for (const [name, method] of Object.entries({ adaptive, grid })) {
        text[name + ".lead"] = percent(method.near);
        text[name + ".leadNote"] = "of the box width, mean error near the surface";
    }
    // The built-in objects also have a count of separate pieces.
    for (const [name, count] of Object.entries(result.pieces ?? {})) {
        text[name + ".pieces"] = String(count);
    }
    // The grid fitted for Catmull-Rom interpolation. The saved files do not have it yet.
    if (!fitMs) text["grid.smooth"] = result.smooth?.near.toFixed(5) ?? "not measured yet";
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
    const { total, adaptive, grid, pieces, smooth } = result;
    const extra = (name) => Math.abs(pieces[name] - pieces.original);
    const pick = (a, b) => (a === b ? "tie" : a < b ? "adaptive" : "grid");
    const ahead = {
        kept: total ? pick(-adaptive.kept, -grid.kept) : "tie",
        pieces: pieces ? pick(extra("adaptive"), extra("grid")) : "tie",
        near: pick(adaptive.near, grid.near),
        smooth: smooth ? pick(adaptive.near, smooth.near) : "tie",
        volume: pick(adaptive.volume, grid.volume),
    };
    return { ...ahead, lead: ahead.near };
}
