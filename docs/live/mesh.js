// Only called in the worker. Expand faces to triples here, then weld exact
// coordinates and check edge and vertex links in C++ before fitting.
async function triangles(file) {
    const limit = 20000;
    if (file.size > 4 * 1024 * 1024) throw Error("File too large. Export a mesh under 4 MiB.");
    if (!/\.(obj|stl)$/i.test(file.name)) throw Error("Choose an OBJ or STL mesh.");
    const bytes = await file.arrayBuffer();
    const data = new DataView(bytes);
    const result = [];
    const invalid = () => {
        throw Error("Broken mesh. Check the vertices and face indices.");
    };
    const large = () => {
        throw Error("Too much geometry. Use at most 20,000 triangles.");
    };
    const vertex = (parts) => {
        if (parts.length !== 3 || !parts.every((v) => Number.isFinite(Number(v)))) invalid();
        return parts.map(Number);
    };
    const emit = (a, b, c) => {
        if (result.length >= limit * 9) large();
        result.push(...a, ...b, ...c);
    };
    const stl = /\.stl$/i.test(file.name);
    if (stl && bytes.byteLength >= 84 && 84 + 50 * data.getUint32(80, true) === file.size) {
        if (data.getUint32(80, true) > limit) large();
        for (let i = 96; i < file.size; i += 50) {
            for (let j = 0; j < 36; j += 4) result.push(data.getFloat32(i + j, true));
        }
    } else {
        const text = new TextDecoder().decode(bytes);
        if (text.includes("\0")) invalid();
        const vertices = [];
        let stage = "solid";
        for (const raw of text.split(/\r\n?|\n/)) {
            const line = raw.split("#", 1)[0].trim();
            if (!line) continue;
            if (line.length > 16384) large();
            const [key, ...args] = line.split(/\s+/);
            if (stl) {
                if (stage === "facet" && key === "endsolid") {
                    stage = "done";
                    continue;
                }
                if (key !== stage) invalid();
                if (key === "solid") stage = "facet";
                if (key === "facet") {
                    if (args.shift() !== "normal") invalid();
                    vertex(args);
                    stage = "outer";
                }
                if (key === "outer") {
                    if (args.join(" ") !== "loop") invalid();
                    stage = "vertex";
                }
                if (key === "vertex") {
                    vertices.push(vertex(args));
                    if (vertices.length === 3) {
                        emit(...vertices);
                        vertices.length = 0;
                        stage = "endloop";
                    }
                }
                if (key === "endloop") stage = "endfacet";
                if (key === "endfacet") stage = "facet";
            } else if (key === "v") {
                if (vertices.length >= 60000) large();
                vertices.push(vertex(args.slice(0, 3)));
            } else if (key === "f") {
                if (args.length < 3) invalid();
                if (args.length > 4)
                    throw Error("Triangulate OBJ faces with more than four corners.");
                const face = args.map((token) => {
                    const index = Number(token.split("/", 1)[0]);
                    const v = vertices[index < 0 ? vertices.length + index : index - 1];
                    if (!Number.isInteger(index) || !v) invalid();
                    return v;
                });
                emit(...face);
                if (face.length === 4) emit(face[0], face[2], face[3]);
            }
        }
        if (stl && stage !== "done") invalid();
    }
    if (!result.length || !result.every(Number.isFinite)) invalid();
    const lo = [Infinity, Infinity, Infinity],
        hi = lo.map((x) => -x);
    result.forEach((v, i) => {
        lo[i % 3] = Math.min(lo[i % 3], v);
        hi[i % 3] = Math.max(hi[i % 3], v);
    });
    const spans = hi.map((x, i) => x - lo[i]);
    const width = Math.max(...spans);
    if (!Number.isFinite(width) || !Math.min(...spans)) {
        throw Error("Flat or invalid mesh. Use a closed 3D object.");
    }
    return Float64Array.from(result, (v, i) => ((v - lo[i % 3] - spans[i % 3] / 2) / width) * 1.65);
}
