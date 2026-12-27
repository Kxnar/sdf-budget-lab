"use strict";

const byId = (id) => document.getElementById(id);
const selected = (name) => document.querySelector(`input[name="${name}"]:checked`).value;
const pair = document.querySelector(".pair");
const methods = [
    ["uniform", "f32", "Uniform grid"],
    ["adaptive_mse", "f32", "Adaptive · MSE"],
    ["adaptive_risk", "f32", "Adaptive · MSE + sign"],
    ["packed", "f32", "Packed · Float32"],
    ["packed", "q16", "Packed · 16-bit"],
    ["packed", "q8", "Packed · 8-bit"],
];
const choices = methods.map(([, , title], i) => {
    const label = document.createElement("label");
    label.innerHTML = `<input type="radio" name="method" value="${i}" ${i ? "" : "checked"}>
        <span>${title}</span><b></b><span class="track"><i></i></span>`;
    byId("choices").append(label);
    return label;
});

// The grid has a single resolution. For trees, every coarser leaf covers an
// integer number of squares on the finest lattice. Split planes belong to +x/+y.
function slice(cells) {
    const n = Math.max(...cells.map((cell) => cell[2]));
    const lattice = Array(n * n);
    for (const cell of cells) {
        const [x, y, divisions] = cell;
        const step = n / divisions;
        for (let j = y * step; j < (y + 1) * step; j++) {
            lattice.fill(cell, j * n + x * step, j * n + (x + 1) * step);
        }
    }
    return (x, y) => {
        const s = (x + 1) / 2;
        const t = (y + 1) / 2;
        const [i, j, divisions, a, b, c, d] = lattice[Math.floor(t * n) * n + Math.floor(s * n)];
        const u = s * divisions - i;
        const v = t * divisions - j;
        return (1 - v) * (a + u * (b - a)) + v * (c + u * (d - c));
    };
}

const ring = (x, y) => Math.abs(Math.sqrt(x * x + y * y) - 0.55) - 0.04;
const spheres = (x, y) => Math.sqrt((Math.abs(x) - 0.32) ** 2 + y * y) - 0.3;
const span = 1.5;
const size = byId("truth").width;
const colours = [
    [12, 24, 41],
    [76, 67, 141],
    [179, 67, 120],
    [250, 131, 87],
    [255, 237, 162],
];
const heat = Array.from({ length: 401 }, (_, i) => {
    const k = Math.min(3, Math.floor(i / 100));
    return colours[k].map((c, j) => c + (colours[k + 1][j] - c) * (i / 100 - k));
});

function shade(distance, reference, errorMode, stripe) {
    if (errorMode) {
        return heat[Math.min(400, Math.round(Math.abs(distance - reference) * 5000))];
    }
    if (reference < 0 && distance >= 0) return stripe ? [255, 150, 124] : [202, 81, 73];
    if (reference >= 0 && distance < 0) return [255, 207, 98];

    // Contours follow the actual signed distance, with emphasis near the surface.
    const magnitude = Math.abs(distance);
    const line = Math.max(0, 1 - Math.abs(magnitude - Math.round(magnitude * 20) / 20) / 0.003);
    const glow = Math.max(0, 1 - magnitude / 0.17) ** 2;
    if (distance < 0) {
        return [
            38 + 34 * glow + 95 * line,
            177 + 50 * glow + 26 * line,
            179 + 28 * glow + 38 * line,
        ];
    }
    const light = line * 0.56 + glow * 0.72;
    return [12 + 43 * light, 24 + 77 * light, 41 + 97 * light];
}

function draw(canvas, truth, query, cells, errorMode) {
    const ctx = canvas.getContext("2d");
    const image = ctx.createImageData(size, size);
    let offset = 0;
    for (let j = 0; j < size; j++) {
        const y = (0.5 - (j + 0.5) / size) * span;
        for (let i = 0; i < size; i++) {
            const x = ((i + 0.5) / size - 0.5) * span;
            const reference = truth(x, y);
            const distance = query ? query(x, y) : reference;
            const colour = shade(distance, reference, errorMode, (i + j) % 17 < 10);
            image.data[offset++] = colour[0];
            image.data[offset++] = colour[1];
            image.data[offset++] = colour[2];
            image.data[offset++] = 255;
        }
    }
    ctx.putImageData(image, 0, 0);
    if (cells) {
        ctx.strokeStyle = "rgba(208, 225, 255, .49)";
        ctx.lineWidth = 1.5;
        ctx.beginPath();
        for (const [i, j, n] of cells) {
            const side = (2 * size) / (n * span);
            ctx.rect(size / 2 + (i - n / 2) * side, size / 2 - (j + 1 - n / 2) * side, side, side);
        }
        ctx.stroke();
    }
}

function explain(field, isRing) {
    const divisions = field.cells[0][2];
    if (field.method === "uniform") {
        const n = divisions + 1;
        if (n % 2 && isRing) {
            return (
                `With ${n} samples per axis, a layer hits z = 0. ` +
                "Interpolation still thins the tube between samples."
            );
        }
        if (isRing) {
            const offset = (1 / divisions).toFixed(4);
            return (
                `The nearest layers sit ${offset} from the centre plane, beyond the ` +
                "0.04 tube radius. Every stored distance is positive."
            );
        }
        return n % 2
            ? `The ${n}³ grid samples the centre of the 0.04 gap. The distance there is positive.`
            : `The ${n}³ grid straddles the gap. Interpolating between negative samples ` +
                  "fills in the space between the spheres.";
    }
    if (field.method === "packed") {
        return (
            `The tree minimises squared error. ${field.cells.length} leaves meet this plane. ` +
            "Change precision to see how the allocation shifts."
        );
    }
    return field.method === "adaptive_risk"
        ? "A wrong sign adds a penalty to squared error. " +
              "Splits that fix these mistakes become more valuable."
        : "Each split targets the largest drop in mean squared error (MSE) per byte. " +
              "A small distance error can still flip the sign.";
}

let reference, query;
let x = 0.55;
let y = 0;
function inspect() {
    pair.style.setProperty("--x", `${100 * (0.5 + x / span)}%`);
    pair.style.setProperty("--y", `${100 * (0.5 - y / span)}%`);
    pair.classList.add("inspecting");
    byId("hint").hidden = true;
    const a = reference(x, y);
    const b = query(x, y);
    const output = byId("sample");
    output.hidden = false;
    output.textContent =
        `(${x.toFixed(3)}, ${y.toFixed(3)})   Truth ${a.toFixed(4)}   ` +
        `Field ${b.toFixed(4)}   Error ${Math.abs(a - b).toFixed(4)}`;
}

function clearProbe() {
    pair.classList.remove("inspecting");
    byId("hint").hidden = false;
    byId("sample").hidden = true;
}

function update() {
    const shape = selected("shape");
    const cap = Number(selected("budget"));
    const index = Number(selected("method"));
    const isRing = shape === "torus";
    const menu = methods.map(([method, precision]) =>
        fields.find(
            (f) =>
                f.shape === shape &&
                f.budget === cap &&
                f.method === method &&
                f.precision === precision,
        ),
    );
    const field = menu[index];
    const grid = menu[0];
    const errorMode = selected("view") === "error";
    const title = methods[index][2];
    byId("cap").textContent = cap / 1024 + " KiB";
    byId("feature").textContent = isRing ? "a thin ring" : "a narrow gap";
    const story = byId("story");
    if (index !== 0) {
        const target = isRing ? "centreline" : "gap";
        story.textContent =
            `This tree gets ${field.correct} ${target} probes right ` +
            `versus ${grid.correct} for the grid. Volume MAE rises from ` +
            `${grid.volume.toFixed(5)} to ${field.volume.toFixed(5)}.`;
    } else if (grid.correct === 0) {
        const loss = isRing ? "loses the entire ring" : "fills the gap between the spheres";
        story.textContent =
            "The grid has the lowest mean absolute error across the volume, " + `yet it ${loss}.`;
    } else if (isRing) {
        story.textContent =
            `The grid samples the centre plane directly. It captures ` +
            `${grid.correct} of ${grid.count} points along the ring’s centreline.`;
    } else {
        story.textContent =
            "All six fields keep the gap clear at every probe. " +
            "The error map shows where they differ.";
    }
    byId("score-label").textContent = isRing ? "Inside %" : "Gap clear %";
    choices.forEach((label, i) => {
        const percent = (100 * menu[i].correct) / menu[i].count;
        label.querySelector("b").textContent = percent.toFixed(1) + "%";
        label.querySelector("i").style.width = percent + "%";
    });
    byId("score").textContent =
        `${field.correct} / ${field.count} ` +
        (isRing ? "centreline points inside" : "gap points outside");
    byId("explain").textContent = explain(field, isRing);
    byId("field-name").textContent = errorMode ? "Absolute error" : title;
    byId("detail").textContent = index
        ? `${field.cells.length} cells`
        : `${grid.cells[0][2] + 1}³ grid`;
    byId("bytes").textContent = field.bytes.toLocaleString("en-GB");
    for (const key of ["volume", "near", "tail"]) {
        byId(key).textContent = field[key].toFixed(5);
    }
    byId("sign-key").hidden = errorMode;
    byId("error-key").hidden = !errorMode;
    const truth = isRing ? ring : spheres;
    if (truth !== reference) {
        reference = truth;
        x = isRing ? 0.55 : 0;
        y = 0;
        draw(byId("truth"), reference);
    }
    query = slice(field.cells);
    draw(byId("estimate"), reference, query, byId("cells").checked && field.cells, errorMode);
    byId("truth").setAttribute("aria-label", isRing ? "True ring" : "Two separated circles");
    byId("estimate").setAttribute("aria-label", title + ". " + byId("score").textContent);
    if (pair.classList.contains("inspecting")) inspect();
}

const clamp = (t) => Math.min(span / 2, Math.max(-span / 2, t));
for (const plane of document.querySelectorAll(".plane")) {
    function pointer(event) {
        const bounds = plane.getBoundingClientRect();
        x = clamp(((event.clientX - bounds.left) / bounds.width - 0.5) * span);
        y = clamp((0.5 - (event.clientY - bounds.top) / bounds.height) * span);
        inspect();
    }
    plane.addEventListener("pointermove", pointer);
    plane.addEventListener("pointerdown", pointer);
    plane.addEventListener("pointerleave", (event) => {
        if (event.pointerType === "mouse") clearProbe();
    });
}
pair.addEventListener("focus", inspect);
pair.addEventListener("blur", clearProbe);
pair.addEventListener("keydown", (event) => {
    const step = event.shiftKey ? 0.05 : 0.005;
    switch (event.key) {
        case "ArrowLeft":
            x = clamp(x - step);
            break;
        case "ArrowRight":
            x = clamp(x + step);
            break;
        case "ArrowUp":
            y = clamp(y + step);
            break;
        case "ArrowDown":
            y = clamp(y - step);
            break;
        case "Escape":
            clearProbe();
            return;
        default:
            return;
    }
    event.preventDefault();
    inspect();
});
byId("slices").addEventListener("change", update);
byId("reset").addEventListener("click", () => {
    for (const input of byId("slices").querySelectorAll("input")) input.checked = input.defaultChecked;
    clearProbe();
    x = 0.55;
    y = 0;
    update();
});
if (!byId("slices").hidden) update();
