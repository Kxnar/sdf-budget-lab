import { renderer } from "./render.js";

const $ = (id) => document.getElementById(id);
const canvas = document.querySelector("canvas");
const slider = $("budget");
const objects = [...$("objects").children];
const modes = [...$("modes").children];
const defaults = [
    [-0.13, 0.16, 1.94, -0.085],
    [0.42, 0.48, 2.03, 0],
    [0.56, 0.65, 1.99, 0],
    [-0.59, 0.47, 2.3, 0],
    [0.3, 0.34, 2.13, 0],
    [0.42, 0.34, 2.55, 0],
];
const view = { mode: 0, divider: 0.5 };
let gpu, worker, frame, timer, rotating, fittedFile;
let current = null,
    pending = null,
    requested = null;
let model = { id: 0, name: objects[0].title };

function reset() {
    [view.yaw, view.tilt, view.zoom, view.shift] = defaults[current?.id ?? model.id];
    paint();
}

function paint(quick = false) {
    if (!current) return;
    clearTimeout(timer);
    cancelAnimationFrame(frame);
    frame = requestAnimationFrame(() => gpu.draw(view, quick));
    if (quick) timer = setTimeout(() => paint(), 200);
}

function solve() {
    // Six octaves, each with sixteen distinct keyboard stops.
    const step = slider.valueAsNumber;
    const budget = (16 + (step % 16)) * 256 * 2 ** Math.floor(step / 16);
    const label = String(budget / 1024);
    $("amount").textContent = label;
    slider.setAttribute("aria-valuetext", label + " KiB");
    slider.style.setProperty("--pct", (slider.valueAsNumber / 96) * 100 + "%");
    clearTimeout(timer);
    pending = { ...model, budget };
    $("stage").setAttribute("aria-busy", "true");
    if (current && current.budget > budget) {
        for (const el of document.querySelectorAll("td,#time")) el.textContent = "—";
    }
    dispatch();
}

function dispatch() {
    if (!worker || !pending || requested) return;
    requested = pending;
    pending = null;
    const { id, budget, file } = requested;
    worker.postMessage({ id, budget, file: file === fittedFile ? undefined : file });
}

function result({ data }) {
    const done = requested;
    requested = null;
    if (data.error && done.id === model.id && done.file === model.file) {
        if (!done.file || done.file === fittedFile) return fallback(data.error);
        $("error").textContent = data.error;
        $("error").hidden = false;
        $("status").hidden = true;
        model = current?.model ?? { id: 0, name: objects[0].title };
        solve();
    } else if (!data.error) {
        fittedFile = done.file;
        if (data.id === model.id && model.file === done.file) {
            const changed = model !== current?.model;
            current = { ...data, model };
            gpu.upload(data);
            if (changed) reset();
            $("status").hidden = true;
            $("name").textContent = model.name;
            $("leaves").textContent = data.leaves.toLocaleString("en-US") + " cells";
            objects.forEach((el, i) => el.setAttribute("aria-pressed", i === model.id));
            if (!pending || pending.budget >= data.budget) {
                $("packed").textContent = data.field.byteLength.toLocaleString("en-US");
                $("grid").textContent = data.grid.byteLength.toLocaleString("en-US");
                $("adaptiveError").textContent = data.errors[0].toFixed(5);
                $("uniformError").textContent = data.errors[1].toFixed(5);
                $("time").textContent = data.ms
                    ? data.ms.toFixed(1) + " ms"
                    : "Below timer resolution";
            }
            paint(!changed);
        }
    }
    dispatch();
    $("stage").setAttribute("aria-busy", String(!!requested));
}

function change(id, name, file) {
    model = { id, name, file };
    $("error").hidden = true;
    $("status").hidden = false;
    $("status").textContent = file
        ? "Checking and fitting mesh…"
        : "Fitting " + name.toLowerCase() + "…";
    solve();
}

objects.forEach((el, i) => {
    el.onclick = () => {
        if (model.id !== i) change(i, el.title);
    };
});
modes.forEach((el, i) => {
    el.onclick = () => {
        modes.forEach((other) => other.setAttribute("aria-pressed", el === other));
        view.mode = i;
        $("legend").hidden = i !== 1;
        $("split").hidden = i !== 2;
        paint();
    };
});
slider.oninput = solve;
$("reset").onclick = reset;

function moveDivider(value) {
    const pct = Math.min(100, Math.max(0, Math.round(value)));
    view.divider = pct / 100;
    $("divider").style.left = pct + "%";
    $("divider").setAttribute("aria-valuenow", pct);
    paint(true);
}
function slide(e) {
    const rect = canvas.getBoundingClientRect();
    moveDivider((100 * (e.clientX - rect.left)) / rect.width);
}
$("divider").onpointerdown = (e) => {
    $("divider").setPointerCapture(e.pointerId);
    slide(e);
};
$("divider").onpointermove = (e) => {
    if ($("divider").hasPointerCapture(e.pointerId)) slide(e);
};
$("divider").onkeydown = (e) => {
    const pct = 100 * view.divider;
    const keys = { ArrowLeft: pct - 2, ArrowRight: pct + 2, Home: 0, End: 100 };
    if (Object.hasOwn(keys, e.key)) {
        e.preventDefault();
        moveDivider(keys[e.key]);
    }
};

function rotate(dx, dy) {
    view.yaw += dx;
    view.tilt += dy;
    view.shift *= Math.exp(-2 * Math.hypot(dx, dy));
    paint(true);
}
canvas.onpointerdown = (e) => {
    canvas.setPointerCapture(e.pointerId);
    rotating = e;
};
canvas.onpointermove = (e) => {
    if (rotating?.pointerId !== e.pointerId) return;
    rotate((rotating.clientX - e.clientX) * 0.009, (e.clientY - rotating.clientY) * 0.009);
    rotating = e;
};
canvas.onlostpointercapture = () => {
    rotating = null;
};
canvas.onkeydown = (e) => {
    const step = e.shiftKey ? 0.4 : 0.1;
    const keys = {
        ArrowLeft: [step, 0],
        ArrowRight: [-step, 0],
        ArrowUp: [0, -step],
        ArrowDown: [0, step],
    };
    if (Object.hasOwn(keys, e.key)) {
        e.preventDefault();
        rotate(...keys[e.key]);
    } else if (e.key === "Home") {
        e.preventDefault();
        reset();
    }
};

function openMesh(file) {
    if (file && worker)
        change(5, file.name.length > 28 ? file.name.slice(0, 24) + "…" : file.name, file);
}
$("upload").onclick = () => $("file").click();
$("file").onchange = (e) => {
    openMesh(e.target.files[0]);
    e.target.value = "";
};
window.ondragover = (e) => {
    e.preventDefault();
    document.body.classList.add("dropping");
};
window.ondragleave = () => document.body.classList.remove("dropping");
window.ondrop = (e) => {
    e.preventDefault();
    document.body.classList.remove("dropping");
    openMesh(e.dataTransfer.files[0]);
};

function fallback(e) {
    if (e) console.error(e);
    clearTimeout(timer);
    cancelAnimationFrame(frame);
    current = null;
    worker?.terminate();
    worker = null;
    $("status").hidden = true;
    $("fallback").hidden = false;
    $("stage").setAttribute("aria-busy", "false");
    for (const el of document.querySelectorAll("input,button")) el.disabled = true;
}

async function start() {
    if (!window.WebAssembly || !window.Worker) return fallback();
    gpu = await renderer(canvas);
    canvas.addEventListener("webglcontextlost", fallback);
    new ResizeObserver(() => paint()).observe(canvas);
    worker = new Worker("worker.js");
    worker.onmessage = result;
    worker.onerror = fallback;
    solve();
}
start().catch(fallback);
