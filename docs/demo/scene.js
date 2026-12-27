"use strict";

(() => {
    const el = (id) => document.getElementById(id);
    const scene = el("scene");
    const gl = scene.getContext("webgl2", { alpha: false, antialias: false });
    if (!gl || !window.Worker) {
        el("slices").prepend("3D unavailable here. Explore the same idea in slices.");
        return;
    }

    // Both halves use the same light, camera and raster. Alpha encodes the
    // classification before any enlargement of the error markers.
    function renderer() {
        const program = gl.createProgram();
        function shader(type, source) {
            const part = gl.createShader(type);
            gl.shaderSource(part, "#version 300 es\n" + source);
            gl.compileShader(part);
            if (!gl.getShaderParameter(part, gl.COMPILE_STATUS)) {
                throw new Error(gl.getShaderInfoLog(part));
            }
            gl.attachShader(program, part);
        }
        shader(
            gl.VERTEX_SHADER,
            `
            void main() {
                vec2 p = vec2(gl_VertexID == 1 ? 3. : -1., gl_VertexID == 2 ? 3. : -1.);
                gl_Position = vec4(p, 0., 1.);
            }`,
        );
        shader(
            gl.FRAGMENT_SHADER,
            `
            precision highp float;
            precision highp int;
            uniform highp sampler2D surface;
            uniform mat3 basis;
            uniform bool marks;
            out vec4 colour;

            void main() {
                ivec2 size = textureSize(surface, 0) / ivec2(1, 2);
                int side = int(gl_FragCoord.x) / size.x;
                ivec2 p = ivec2(int(gl_FragCoord.x) % size.x, size.y - 1 - int(gl_FragCoord.y));
                vec2 uv = (vec2(p) + 0.5) / vec2(size);
                p.y += side * size.y;
                vec4 data = texelFetch(surface, p, 0);
                vec2 pos = uv * 2. - 1.;
                float glow = exp(-1.7 * dot(pos,pos));
                vec3 c = mix(vec3(.038,.074,.123),vec3(.090,.17,.226),glow);
                vec2 grid = abs(fract(uv * vec2(24.,16.)) - .5);
                c += .11 * (1. - smoothstep(.012,.065,length(grid)));
                if (data.a > .5) {
                    vec3 n = normalize((data.rgb * 255. - 128.) * basis);
                    vec3 light = normalize(vec3(-.5, .82, .68));
                    float diffuse = max(0., dot(n, light));
                    float rim = pow(1. - clamp(n.z,0.,1.), 3.);
                    float shine = pow(max(0., dot(n,normalize(light + vec3(0.,0.,1.)))), 26.);
                    float soft = .58 + .42 * smoothstep(-1.4,1.45,-pos.x-pos.y);
                    c = mix(vec3(.017,.16,.21),vec3(.33,.92,.84),diffuse) * soft;
                    c += vec3(.16,.33,.30) * max(0.,n.z) * soft;
                    c += vec3(.42,.71,.75) * (rim * .66 + shine * .48);
                    c += vec3(.015,.12,.16) * max(0.,n.x);
                }
                if (marks && side == 1) {
                    float a = data.a;
                    bool error = a > .2 && a < .8;
                    if (!error && size.x >= 360) {
                        for (int i = -1; i <= 1; ++i) {
                            for (int j = -1; j <= 1; ++j) {
                                ivec2 q = clamp(p+ivec2(i,j),ivec2(0,size.y),ivec2(size.x-1,2*size.y-1));
                                float b = texelFetch(surface,q,0).a;
                                if (b > .2 && b < .8) a = b;
                            }
                        }
                    }
                    if (a > .2 && a < .8) {
                        vec3 ink = a < .5 ? vec3(1.,.29,.22) : vec3(1.,.81,.13);
                        c = mix(c, ink, error ? 1. : .78);
                    }
                }
                colour = vec4(c,1.);
            }`,
        );
        gl.linkProgram(program);
        if (!gl.getProgramParameter(program, gl.LINK_STATUS))
            throw new Error(gl.getProgramInfoLog(program));
        gl.useProgram(program);
        gl.bindTexture(gl.TEXTURE_2D, gl.createTexture());
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
        const unit = (vector) => vector.map((x) => x / Math.hypot(...vector));
        return ({ normals, camera: { width, height, right, down, direction } }) => {
            if (scene.width !== 2 * width) {
                scene.width = 2 * width;
                scene.height = height;
            }
            gl.viewport(0, 0, scene.width, scene.height);
            gl.texImage2D(
                gl.TEXTURE_2D,
                0,
                gl.RGBA,
                width,
                height * 2,
                0,
                gl.RGBA,
                gl.UNSIGNED_BYTE,
                normals,
            );
            gl.uniformMatrix3fv(gl.getUniformLocation(program, "basis"), false, [
                ...unit(right),
                ...unit(down).map((x) => -x),
                ...direction.map((x) => -x),
            ]);
            gl.uniform1i(gl.getUniformLocation(program, "marks"), el("marks").checked);
            gl.drawArrays(gl.TRIANGLES, 0, 3);
        };
    }

    const nav = document.querySelector("nav");
    function view(rays) {
        el("rays").hidden = !rays;
        el("slices").hidden = rays;
        el("how").href = rays ? "#ray-notes" : "#notes";
        el("show-rays").setAttribute("aria-pressed", String(rays));
        el("show-slices").setAttribute("aria-pressed", String(!rays));
        if (!rays && typeof update === "function") update();
    }

    let draw, worker;
    function fallback() {
        nav.hidden = true;
        view(false);
        worker?.terminate();
        el("slices").prepend("3D unavailable here. Explore the same idea in slices.");
    }

    try {
        draw = renderer();
        const blob = new Blob(["(", rayWorker.toString(), ")()"], { type: "text/javascript" });
        const url = URL.createObjectURL(blob);
        worker = new Worker(url);
        URL.revokeObjectURL(url);
    } catch {
        fallback();
        return;
    }
    scene.addEventListener("webglcontextlost", fallback, { once: true });
    worker.onerror = fallback;
    nav.hidden = false;
    el("show-slices").onclick = () => view(false);
    el("show-rays").onclick = () => view(true);
    view(location.hash !== "#slices" && location.hash !== "#notes");

    const format = (n) => n.toLocaleString("en-US");
    const loads = {};
    window.rayData = {};
    function load(group) {
        if (!loads[group])
            loads[group] = new Promise((resolve, reject) => {
                const script = document.createElement("script");
                script.src = "rays/" + group + ".js";
                script.onload = () => resolve(window.rayData[group]);
                script.onerror = reject;
                document.head.append(script);
            });
        return loads[group];
    }

    const memory = el("memory");
    const choice = (name) => document.querySelector('input[name="' + name + '"]:checked').value;
    const choose = (name, value) => {
        document.querySelector('input[name="' + name + '"][value="' + value + '"]').checked = true;
    };
    const menu = () =>
        choice("solid") === "washer" ? [8, 16, 32, 64, 128, 256, 384] : [8, 16, 32, 64, 96];
    const sent = new Set();
    let azimuth = 28,
        elevation = 25,
        current,
        queued,
        last;
    function present(frame, job) {
        last = frame;
        const { width, height } = frame.camera;
        const { field, cap, shape, a, b } = job;
        const passed =
            field.components === 1 && !field.chi && !field.boundary && !field.nonmanifold;
        draw(frame);
        el("mesh").textContent = passed ? "✓ Mesh passed" : "Mesh failed";
        el("mesh").classList.toggle("failed", !passed);
        el("mesh").title =
            field.components +
            " components · Euler " +
            field.chi +
            " · " +
            field.boundary +
            " open edges · " +
            field.nonmanifold +
            " nonmanifold edges";
        el("ray-count").textContent = format(width * height) + " rays in this view";
        el("missed").textContent = format(frame.missed);
        el("extra").textContent = format(frame.extra);
        el("camera").textContent = Math.round(a) + "° / " + Math.round(b) + "°";
        const subject = shape === "washer" ? "washer" : "ring";
        el("ray-summary").textContent =
            frame.hits === 0
                ? "At " + cap + " KiB the grid loses the whole ring at this angle."
                : passed && frame.missed
                  ? "The " +
                    subject +
                    " passes the mesh check, but rays still slip past its " +
                    (shape === "washer" ? "edges." : "surface.")
                  : !passed
                    ? "At " + cap + " KiB the compressed " + subject + " fails the mesh check."
                    : "The mesh passes and this view has no missed rays.";
        el("retained").textContent =
            "This field retains " + format(field.bytes) + " bytes, including the query object.";
    }

    // Bound the queue to one outstanding render and the latest requested view.
    async function pump() {
        if (current || !queued) return;
        const job = (current = queued);
        queued = null;
        try {
            const data = await load(
                job.shape === "ring" ? "ring" : job.cap > 64 ? "detail" : "washer",
            );
            const key = job.shape + "-" + job.fit + "-" + job.cap;
            job.field = data.fields[key];
            const camera = rayCamera(data.model, job.a, job.b, job.preview ? 144 : 480);
            worker.postMessage({
                key,
                field: sent.has(key) ? null : job.field,
                camera,
                model: data.model,
            });
            sent.add(key);
        } catch {
            fallback();
        }
    }
    worker.onmessage = ({ data }) => {
        if (
            !queued ||
            (current.preview &&
                current.cap === queued.cap &&
                current.fit === queued.fit &&
                current.shape === queued.shape)
        )
            present(data, current);
        current = null;
        if (queued) pump();
        else {
            el("progress").textContent = "";
            scene.setAttribute("aria-busy", "false");
        }
    };
    function refresh(preview = false) {
        const cap = menu()[memory.value];
        el("memory-value").textContent = cap + " KiB";
        memory.setAttribute("aria-valuetext", cap + " KiB");
        scene.setAttribute("aria-busy", "true");
        el("progress").textContent = "Tracing…";
        queued = {
            cap,
            shape: choice("solid"),
            fit: choice("fit"),
            a: azimuth,
            b: elevation,
            preview,
        };
        pump();
    }

    function preset(ring, typical = false) {
        choose("solid", ring ? "ring" : "washer");
        choose("fit", ring ? "grid" : "guarded");
        el("grid-choice").hidden = !ring;
        memory.max = menu().length - 1;
        memory.value = typical ? 6 : 2;
        el("stops").replaceChildren(
            ...menu().map((value) => {
                const label = document.createElement("span");
                label.textContent = value;
                return label;
            }),
        );
        azimuth = typical ? 200 : 28;
        elevation = typical ? 60 : 25;
        el("marks").checked = true;
        refresh();
    }
    el("restore").onclick = () => preset(false);
    el("typical").onclick = () => preset(false, true);
    for (const input of document.querySelectorAll('[name="solid"]')) {
        input.onchange = () => preset(input.value === "ring");
    }
    for (const input of document.querySelectorAll('[name="fit"]')) input.onchange = () => refresh();
    el("marks").onchange = () => {
        if (last) draw(last);
    };
    memory.oninput = () => refresh(true);
    memory.onchange = () => refresh();
    function rotate(x, y, preview) {
        azimuth = (azimuth + x + 360) % 360;
        elevation = Math.min(90, Math.max(-90, elevation + y));
        refresh(preview);
    }
    let pointer;
    scene.onpointerdown = (event) => {
        if (pointer || event.button !== 0) return;
        scene.setPointerCapture(event.pointerId);
        pointer = event;
    };
    scene.onpointermove = (event) => {
        if (event.pointerId !== pointer?.pointerId) return;
        const scale = 480 / scene.clientWidth;
        rotate(
            (event.clientX - pointer.clientX) * scale,
            (event.clientY - pointer.clientY) * scale,
            true,
        );
        pointer = event;
    };
    scene.onlostpointercapture = () => {
        pointer = null;
        refresh();
    };
    scene.onkeydown = (event) => {
        const step = event.shiftKey ? 15 : 5;
        const movement = {
            ArrowUp: [0, step],
            ArrowDown: [0, -step],
            ArrowLeft: [-step, 0],
            ArrowRight: [step, 0],
        };
        if (movement[event.key]) {
            event.preventDefault();
            rotate(...movement[event.key], false);
        }
    };
    // Paint the controls before requesting any field payload.
    requestAnimationFrame(() =>
        requestAnimationFrame(() => {
            if (!current && !last && !nav.hidden) preset(false);
        }),
    );
})();
