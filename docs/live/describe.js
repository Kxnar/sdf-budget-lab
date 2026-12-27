// Turn one result into the text on the page. No DOM and no styling here, so
// tests/live.cjs can check the words against the measurements.
// The error near the surface as a percentage of the width of the box around the shape,
// which is two units.
export const percent = (error) => (50 * error).toPrecision(2);

export function headline({ budget, adaptive, grid }) {
    return (
        `At ${budget / 1024} KiB the solver is off by ${percent(adaptive.near)}% of the box width ` +
        `near the surface, on average. The trilinear 8-bit grid is off by ${percent(grid.near)}%.`
    );
}

// About the thin parts of one shape at one size. The grid's share depends on where the
// shape lies between its samples and on how the grid is read, so claim nothing wider.
export function thinParts(result, thin) {
    return [kept(result, thin), cubicAhead(result)].join(" ").trim();
}

// The large numbers compare the solver with the trilinear grid only. So say it in the same
// place when the refitted cubic grid is better than both.
function cubicAhead({ adaptive, grid, smooth }) {
    if (!smooth || smooth.near >= Math.min(adaptive.near, grid.near)) return "";
    const error = percent(smooth.near);
    return `The refitted cubic grid has the lowest error near the surface, ${error}%.`;
}

function kept({ total, adaptive, grid }, thin) {
    if (!total) return "";
    const count = adaptive.kept === total ? `all ${total}` : `${adaptive.kept} of ${total}`;
    const points = `${count} test points inside ${thin}`;
    if (adaptive.kept === grid.kept) return `At this size both keep ${points}.`;
    const other = grid.kept === total ? `all ${total}` : grid.kept;
    return `At this size the solver keeps ${points}. The trilinear grid keeps ${other}.`;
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
    const { total, adaptive, grid, plain, smooth, pieces, fitMs, solveMs } = result;
    const text = {
        name: model.name,
        headline: headline(result),
        thinParts:
            model.tried?.budget === result.budget
                ? model.tried.text
                : thinParts(result, model.thin),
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
        text[name + ".leadNote"] = "of the box width";
    }
    // The built-in objects also have a count of separate pieces.
    if (pieces) {
        for (const name of ["original", "adaptive", "grid"]) {
            text[name + ".pieces"] = String(pieces[name]);
        }
    }
    // The grid fitted for Catmull-Rom interpolation. It is only measured for those objects.
    if (smooth) text["grid.smooth"] = percent(smooth.near) + "%";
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
