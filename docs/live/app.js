// Connects the page to the engine and the renderer. Text goes into elements with
// a data-value attribute and state goes into data and aria attributes. README.md
// lists them. Nothing here depends on class names, layout or colours.
import { createEngine } from "./engine.js";
import { renderer } from "./render.js";
import { values, winners } from "./describe.js";
import { objects, imported, opening, budgets } from "./objects.js";

const $ = (id) => document.getElementById(id);
const all = (selector) => [...document.querySelectorAll(selector)];
const root = document.documentElement;
const canvas = $("canvas");
const slider = $("budget");
const camera = {
    yaw: 0,
    tilt: 0,
    zoom: 2,
    shift: 0,
    divider: 0.5,
    view: opening.view,
};

let gpu, engine, frame, settle, rotating;
let model = objects[opening.object];
let shown = null; // { result, model } for the fields on screen.

const setState = (state) => {
    const leavingFit = document.activeElement === $("cancel") && state !== "fitting";
    root.dataset.state = state;
    const busy = ["loading", "fitting", "updating"].includes(state);
    $("stage").setAttribute("aria-busy", String(busy));
    if (leavingFit) $("upload").focus({ preventScroll: true });
};

// Drawing

function draw(quick = false) {
    if (!shown) return;
    clearTimeout(settle);
    cancelAnimationFrame(frame);
    frame = requestAnimationFrame(() => gpu.draw(camera, quick));
    if (quick) settle = setTimeout(draw, 200);
}

function resetCamera() {
    [camera.yaw, camera.tilt, camera.zoom, camera.shift] = (shown?.model ?? model).camera;
    draw();
}

function setView(view) {
    camera.view = root.dataset.view = view;
    for (const el of all("button[data-view]")) {
        el.setAttribute("aria-pressed", String(el.dataset.view === view));
    }
    $("legend").hidden = view !== "cost";
    $("split").hidden = view !== "compare";
    draw();
}

// Choosing what to show

function request() {
    const budget = budgets[slider.valueAsNumber];
    for (const el of all('[data-value="budget"]')) el.textContent = budget / 1024;
    slider.setAttribute("aria-valuetext", budget / 1024 + " KiB");
    slider.style.setProperty("--filled", (100 * slider.valueAsNumber) / slider.max + "%");
    for (const tick of $("ticks").children) {
        tick.toggleAttribute("data-selected", tick.dataset.index === slider.value);
    }
    if (model === shown?.model) setState("updating");
    else if (!model.file) wait("loading", `Loading ${model.name}…`);
    engine?.request(model, budget);
}

function choose(next) {
    if (next === model && root.dataset.state !== "failed") return;
    model = next;
    $("error").hidden = true;
    for (const el of all("[data-object]")) {
        el.setAttribute("aria-pressed", String(objects[el.dataset.object] === next));
    }
    // Reading a file comes before the first progress message.
    if (next.file) {
        progress(0, next);
        $("cancel").focus();
    }
    request();
}

function wait(state, text) {
    setState(state);
    $("progressText").textContent = text;
}

function progress(done, { name }) {
    if (root.dataset.state !== "fitting") {
        for (const el of all("[data-value]:not([data-value=budget])")) el.textContent = "—";
        for (const el of all('[data-value="lead.unit"]')) el.textContent = "";
        for (const el of all("[data-winner]")) el.dataset.winner = "tie";
    }
    wait("fitting", `Fitting ${name}… ${Math.round(100 * done)}%`);
    $("progress").value = done;
}

function show(result, from) {
    const changed = shown?.model !== from;
    shown = { result, model: from };
    $("stage").dataset.shape = from.key ?? "mesh";
    gpu.upload(result);
    for (const [name, text] of Object.entries(values(result, from))) {
        for (const el of all(`[data-value="${name}"]`)) el.textContent = text;
    }
    const ahead = winners(result);
    $("smooth").hidden = result.smooth?.near == null || Boolean(from.file);
    for (const el of all("[data-measure]")) el.dataset.winner = ahead[el.dataset.measure];
    // An import has no known thin parts and no field file.
    for (const el of all("[data-thin-only]")) el.hidden = !result.total;
    for (const el of all("[data-source]")) {
        el.hidden = (el.dataset.source === "import") !== Boolean(from.file);
    }
    setState("ready");
    if (changed) resetCamera();
    else draw(true);
}

// Return to what was on screen, or to the opening object if nothing was yet.
function goBack() {
    choose(shown?.model ?? objects[opening.object]);
}

function failed(error, from) {
    if (shown || from.file) goBack();
    else wait("failed", "");
    $("error").textContent = from.file
        ? error.message
        : `Could not load ${from.name}. ${error.message}`;
    $("error").hidden = false;
}

function unsupported(reason) {
    if (reason instanceof Error) console.error(reason);
    clearTimeout(settle);
    cancelAnimationFrame(frame);
    engine?.stop();
    engine = shown = null;
    setState("unsupported");
    $("fallback").hidden = false;
    for (const el of all("input,button")) el.disabled = true;
}

// Input

function moveDivider(value) {
    const percent = Math.min(100, Math.max(0, Math.round(value)));
    camera.divider = percent / 100;
    $("split").style.setProperty("--divider", percent + "%");
    $("divider").setAttribute("aria-valuenow", percent);
    draw(true);
}

function slideDivider(event) {
    const box = canvas.getBoundingClientRect();
    moveDivider((100 * (event.clientX - box.left)) / box.width);
}

function rotate(dx, dy) {
    camera.yaw += dx;
    camera.tilt += dy;
    camera.shift *= Math.exp(-2 * Math.hypot(dx, dy));
    draw(true);
}

function onKeys(element, keys) {
    element.addEventListener("keydown", (event) => {
        const action = keys(event)[event.key];
        if (!action) return;
        event.preventDefault();
        action();
    });
}

function listen() {
    slider.oninput = request;
    $("cancel").onclick = goBack;
    $("reset").onclick = resetCamera;
    for (const el of all("[data-object]")) el.onclick = () => choose(objects[el.dataset.object]);
    for (const el of all("button[data-view]")) el.onclick = () => setView(el.dataset.view);

    const divider = $("divider");
    divider.onpointerdown = (event) => {
        divider.setPointerCapture(event.pointerId);
        slideDivider(event);
    };
    divider.onpointermove = (event) => {
        if (divider.hasPointerCapture(event.pointerId)) slideDivider(event);
    };
    onKeys(divider, () => ({
        ArrowLeft: () => moveDivider(100 * camera.divider - 2),
        ArrowRight: () => moveDivider(100 * camera.divider + 2),
        Home: () => moveDivider(0),
        End: () => moveDivider(100),
    }));

    canvas.onpointerdown = (event) => {
        canvas.setPointerCapture(event.pointerId);
        rotating = event;
    };
    canvas.onpointermove = (event) => {
        if (rotating?.pointerId !== event.pointerId) return;
        rotate(
            (rotating.clientX - event.clientX) * 0.009,
            (event.clientY - rotating.clientY) * 0.009,
        );
        rotating = event;
    };
    canvas.onlostpointercapture = () => {
        rotating = null;
    };
    onKeys(canvas, ({ shiftKey }) => {
        const step = shiftKey ? 0.4 : 0.1;
        return {
            ArrowLeft: () => rotate(step, 0),
            ArrowRight: () => rotate(-step, 0),
            ArrowUp: () => rotate(0, -step),
            ArrowDown: () => rotate(0, step),
            Home: resetCamera,
        };
    });

    const open = (file) => file && engine && choose(imported(file));
    $("upload").onclick = () => $("file").click();
    $("file").onchange = (event) => {
        open(event.target.files[0]);
        event.target.value = "";
    };
    window.ondragover = (event) => {
        event.preventDefault();
        root.dataset.dropping = "";
    };
    window.ondragleave = () => delete root.dataset.dropping;
    window.ondrop = (event) => {
        event.preventDefault();
        delete root.dataset.dropping;
        open(event.dataTransfer.files[0]);
    };
}

async function start() {
    budgets.forEach((budget, index) => {
        const tick = document.createElement("span");
        tick.dataset.index = index;
        tick.textContent = budget / 1024;
        $("ticks").appendChild(tick);
    });
    slider.max = budgets.length - 1;
    slider.value = budgets.indexOf(opening.budget);
    listen();
    // Load the first fields while the shaders compile.
    const drawing = renderer(canvas);
    engine = createEngine({
        budgets,
        onprogress: progress,
        onresult: (result, from) => {
            drawing.then(() => from === model && engine && show(result, from)).catch(unsupported);
        },
        onerror: failed,
    });
    request();
    gpu = await drawing;
    canvas.addEventListener("webglcontextlost", unsupported);
    new ResizeObserver(() => draw()).observe(canvas);
    setView(opening.view);
}

if (location.hash === "#how") $("how").open = true;
for (const link of all('a[href="#how"]')) {
    link.onclick = () => {
        $("how").open = true;
    };
}
start().catch(unsupported);
